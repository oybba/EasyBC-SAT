//
// split-count SAT search for differential characteristics with non-integer
// S-box weights. Ported from NewEasyBClin (SATSolver.cpp, searchSplitObjective).
//
// Model: every S-box call has unary integer-weight bits (weight = weightScale)
// and one flag bit per distinct fractional weight (weight < weightScale);
// AND/OR and modular-addition probability bits are integer bits.
// No weighted total counter is built. Instead the search
//   1. minimises the number of integer bits (binary search, fractions free);
//   2. visits count profiles (integer count, count of every fraction class)
//      in increasing total weight; each query only bounds the count of every
//      group with an ordinary sequential counter. The first feasible profile
//      is optimal (all cheaper profiles were refuted).
// With speedup2, proven lower bounds of shorter rounds are projected onto the
// group counters (Matsui-like bounding conditions).
//

#include "differential/DiffSATcons.h"
#include "differential/DiffSBSAT.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <queue>
#include <sstream>
#include <stdexcept>

namespace {

using SplitClock = std::chrono::steady_clock;

struct SplitGroup {
    int weight = 0;
    std::vector<int> literals;      // CNF variables of the probability bits
    std::vector<size_t> positions;  // index in dp_weight (round order)
};

enum class SplitStatus { SAT, UNSAT, UNKNOWN };

const char *statusText(SplitStatus s) {
    return s == SplitStatus::SAT ? "SAT" : s == SplitStatus::UNSAT ? "UNSAT" : "UNKNOWN";
}

struct SplitAnswer {
    SplitStatus status = SplitStatus::UNKNOWN;
    std::vector<char> assignment;   // index = variable, 1 = true
    std::string model, solution;
};

// SAT solver output: DIMACS "v" lines (kissat / cadical / glucose) or the
// bracketed assignment array printed after "s SATISFIABLE" (Mallob setup).
SplitStatus parseSolverOutput(const std::string &path, int variables, std::vector<char> &assignment) {
    assignment.assign(static_cast<size_t>(variables) + 1, 0);
    std::ifstream in(path);
    std::string line;
    SplitStatus status = SplitStatus::UNKNOWN;
    bool afterSat = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.rfind("s ", 0) == 0) {
            if (line.find("UNSATISFIABLE") != std::string::npos) status = SplitStatus::UNSAT;
            else if (line.find("SATISFIABLE") != std::string::npos) { status = SplitStatus::SAT; afterSat = true; }
            continue;
        }
        const bool vLine = line.rfind("v ", 0) == 0;
        const bool arrayLine = afterSat && line.find('[') != std::string::npos;
        if (!vLine && !arrayLine) continue;
        std::string body = vLine ? line.substr(1) : line;
        for (char &ch : body)
            if (ch == '[' || ch == ']' || ch == ',') ch = ' ';
        std::istringstream iss(body);
        long long literal;
        while (iss >> literal) {
            if (literal == 0) {
                if (vLine) break;
                continue;
            }
            const long long variable = std::llabs(literal);
            if (literal > 0 && variable <= variables) assignment[static_cast<size_t>(variable)] = 1;
        }
    }
    return status;
}

// Every clause of the generated CNF must be satisfied by the parsed witness.
bool witnessSatisfies(const std::string &cnf, const std::vector<char> &assignment) {
    std::ifstream in(cnf);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == 'c' || line[0] == 'p' || line[0] == '\r') continue;
        std::istringstream iss(line);
        long long literal;
        bool satisfied = false;
        while (iss >> literal && literal != 0) {
            const auto variable = static_cast<size_t>(std::llabs(literal));
            const bool value = variable < assignment.size() && assignment[variable];
            if ((literal > 0) == value) satisfied = true;
        }
        if (!satisfied) return false;
    }
    return true;
}

void appendClause(const std::string &path, const std::vector<int> &clause, int &clauseCounter) {
    std::ofstream out(path, std::ios::app);
    for (int literal : clause) out << literal << " ";
    out << "0\n";
    clauseCounter++;
}

} // namespace


std::string DiffSBSAT::splitWeightText(long long value) const {
    if (value < 0) return "-1";
    if (value % this->weightScale == 0) return std::to_string(value / this->weightScale);
    std::ostringstream stream;
    stream << std::setprecision(12) << static_cast<double>(value) / this->weightScale;
    return stream.str();
}


void DiffSBSAT::resetModelState() {
    this->tanNameMxIndex.clear();
    this->rtnMxIndex.clear();
    this->rtnIdxSave.clear();

    this->AtoSbox.clear();
    this->clauseCounter = 0;
    this->auxiliary_var_u.clear();

    this->dp_weight.clear();
    this->dp_weight_value.clear();

    this->xCounter = 1;
    this->dCounter = 1;
    this->ACounter = 1;
    this->PCounter = 1;
    this->fCounter = 1;
    this->yCounter = 1;
    this->lastRoundACounter = 1;
    this->lastRoundPCounter = 1;
    this->allRoundACounters.clear();
    this->allRoundPCounters.clear();
    this->differentialCharacteristic.clear();
}


void DiffSBSAT::solver_split(bool evaluationMode) {
    if (!isSplitCount())
        throw std::runtime_error("solver_split requires the DC mode with solverch == \"split\"");

    const auto wallStart = SplitClock::now();
    const std::string round = std::to_string(this->currentRound);
    const std::string modelStem = this->pathPrefix + "models/" + this->pathSuffix + round + "_round";
    const std::string resultStem = this->pathPrefix + "results/" + this->pathSuffix + round + "_round";

    std::ofstream queries(resultStem + "_split_queries.txt", std::ios::trunc);
    queries << "probability_method split-count\nprecision " << this->splitPrecision
            << "\nweight_scale " << this->weightScale << "\napproximate " << this->splitApproximate
            << "\nround " << this->currentRound << "\n";

    // ---------------------------------------------------------------- model
    std::vector<SplitGroup> groups;
    std::vector<size_t> roundEnds;   // cumulative dp_weight positions per round
    bool roundsAligned = false;

    auto buildBase = [&](const std::string &path) {
        resetModelState();
        this->modelPath = path;
        std::filesystem::remove(path);
        cryptanalysis();
        if (this->dp_weight.size() != this->dp_weight_value.size())
            throw std::runtime_error("split-count: probability bits and their weights are out of sync");

        // integer group first (largest weight), then fraction classes in decreasing weight
        std::map<int, SplitGroup, std::greater<int>> grouped;
        grouped[this->weightScale].weight = this->weightScale; // the integer group may be empty
        for (size_t i = 0; i < this->dp_weight.size(); ++i) {
            const int w = this->dp_weight_value[i];
            if (w <= 0 || w > this->weightScale)
                throw std::runtime_error("split-count: invalid probability bit weight " + std::to_string(w));
            auto &group = grouped[w];
            group.weight = w;
            group.literals.push_back(this->dp_weight[i]);
            group.positions.push_back(i);
        }
        groups.clear();
        for (auto &entry : grouped) groups.push_back(std::move(entry.second));

        roundEnds.clear();
        size_t accumulated = 0;
        for (const auto &r : this->allRoundPCounters) {
            accumulated += r.size();
            roundEnds.push_back(accumulated);
        }
        roundsAligned = static_cast<int>(roundEnds.size()) == this->currentRound &&
                        accumulated == this->dp_weight.size();
    };

    // Proven optimal (scaled) weights of the shorter rounds 1..R-1.
    std::vector<long long> proven;
    if (!evaluationMode && this->speedup2 && this->startRound == 1 &&
        static_cast<int>(this->finalResults.size()) == this->currentRound - 1)
        proven.assign(this->finalResults.begin(), this->finalResults.end());
    // The optimum is non-decreasing in the number of rounds.
    const long long knownLower = (!evaluationMode && !this->finalResults.empty())
                                 ? std::max<long long>(0, this->finalResults.back()) : 0;

    // Dry build: group structure and block size.
    buildBase(modelStem + "_split_base.cnf");
    std::filesystem::remove(modelStem + "_split_base.cnf");
    if (!proven.empty() && !roundsAligned) {
        std::cout << "[split-count] round boundaries of probability bits are unknown; "
                     "Matsui bounding conditions disabled" << std::endl;
        proven.clear();
    }

    queries << "count_weights";
    for (const auto &group : groups) queries << ' ' << group.weight;
    queries << "\ncount_sizes";
    for (const auto &group : groups) queries << ' ' << group.literals.size();
    queries << "\nmatsui_bounds " << proven.size() << "\n";

    long long evaluationBound = -1;
    if (evaluationMode) {
        if (this->evaluationSize == 0) this->evaluationSize = this->blockSize;
        // physical weight < R * evaluationSize / totalRoundNum   (integer units)
        const long long numerator = static_cast<long long>(this->weightScale) * this->currentRound * this->evaluationSize;
        const long long denominator = this->totalRoundNum;
        evaluationBound = (numerator + denominator - 1) / denominator - 1;
        queries << "evaluation_bound " << evaluationBound << " (" << splitWeightText(evaluationBound) << ")\n";
    }

    // ---------------------------------------------------------------- query
    int sequence = 0;
    auto query = [&](const std::vector<int> &caps) -> SplitAnswer {
        std::string label = caps.size() == 1 ? "integer_bound" : "count_bounds";
        for (int cap : caps) label += ' ' + std::to_string(cap);

        const std::string id = std::to_string(++sequence);
        SplitAnswer answer;
        answer.model = modelStem + "_split_" + id + ".cnf";
        answer.solution = resultStem + "_split_" + id + "-solution.out";
        buildBase(answer.model);

        std::vector<int> effectiveCaps(groups.size());
        for (size_t g = 0; g < groups.size(); ++g)
            effectiveCaps[g] = g < caps.size() ? caps[g] : static_cast<int>(groups[g].literals.size());

        // independent "at most cap" counter for every bounded group
        std::vector<std::vector<std::vector<int>>> aux(groups.size());
        for (size_t g = 0; g < caps.size() && g < groups.size(); ++g) {
            std::vector<int> literals = groups[g].literals;
            const int n = static_cast<int>(literals.size());
            const int k = effectiveCaps[g];
            if (k >= n) continue;
            if (k < 0) { appendClause(this->modelPath, {}, this->clauseCounter); continue; }
            if (k == 0) {
                for (int literal : literals) appendClause(this->modelPath, {-literal}, this->clauseCounter);
                continue;
            }
            aux[g].assign(n - 1, std::vector<int>(k));
            for (auto &row : aux[g])
                for (int &v : row) v = this->xCounter++;
            DiffSATcons::SequentialEncoding(this->modelPath, literals, aux[g], n, k, this->clauseCounter);
        }

        // Matsui-like bounds: a proven lower bound on the weight of a prefix / suffix
        // implies a lower bound on the count of every group in that part, after the
        // other groups contribute their largest possible weight.
        int matsuiConstraints = 0;
        if (!proven.empty()) {
            for (int r = 1; r < this->currentRound; ++r) {
                const size_t cut = roundEnds[r - 1];
                const long long prefixLower = proven[r - 1];                        // first r rounds
                const long long suffixLower = proven[this->currentRound - r - 1];   // last R-r rounds
                std::vector<int> split(groups.size());
                long long maxPrefix = 0, maxSuffix = 0;
                for (size_t h = 0; h < groups.size(); ++h) {
                    const auto &positions = groups[h].positions;
                    split[h] = static_cast<int>(std::lower_bound(positions.begin(), positions.end(), cut) - positions.begin());
                    const int size = static_cast<int>(positions.size());
                    maxPrefix += static_cast<long long>(groups[h].weight) * std::min(effectiveCaps[h], split[h]);
                    maxSuffix += static_cast<long long>(groups[h].weight) * std::min(effectiveCaps[h], size - split[h]);
                }
                for (size_t g = 0; g < groups.size(); ++g) {
                    if (aux[g].empty()) continue;
                    std::vector<int> literals = groups[g].literals;
                    const int n = static_cast<int>(literals.size());
                    const int k = effectiveCaps[g];
                    const long long w = groups[g].weight;
                    const long long ownPrefix = w * std::min(k, split[g]);
                    const long long ownSuffix = w * std::min(k, n - split[g]);

                    // prefix weight >= prefixLower  =>  suffix count of g <= k - need
                    long long missing = prefixLower - (maxPrefix - ownPrefix);
                    if (missing > 0) {
                        const long long m = k - (missing + w - 1) / w;
                        if (m < k) {
                            DiffSATcons::BoundingConditionCase3(this->modelPath, literals, aux[g], split[g],
                                                                static_cast<int>(std::max<long long>(m, -1)), k,
                                                                this->clauseCounter);
                            ++matsuiConstraints;
                        }
                    }
                    // suffix weight >= suffixLower  =>  prefix count of g <= k - need
                    missing = suffixLower - (maxSuffix - ownSuffix);
                    if (missing > 0) {
                        const long long m = k - (missing + w - 1) / w;
                        if (m < k) {
                            DiffSATcons::BoundingConditionCase1(this->modelPath, literals, aux[g], split[g],
                                                                static_cast<int>(std::max<long long>(m, -1)),
                                                                this->clauseCounter);
                            ++matsuiConstraints;
                        }
                    }
                }
            }
        }

        // DIMACS header + non-zero input difference (same convention as solver_para)
        {
            std::ifstream file(this->modelPath);
            std::stringstream body;
            body << file.rdbuf();
            file.close();
            const size_t extra = this->differentialCharacteristic.empty() ? 0 : this->differentialCharacteristic.size() - 1;
            std::ofstream target(this->modelPath, std::ios::trunc);
            target << "p cnf " << this->xCounter - 1 << " " << this->clauseCounter + extra << "\n";
            for (size_t j = 0; j < extra; ++j) {
                for (int v : this->differentialCharacteristic[j]) target << v << " ";
                target << "0\n";
            }
            target << body.str();
        }

        system(("/usr/local/bin/mallob -mono=" + this->modelPath + " -t=" + std::to_string(this->gurobiThreads) +
                " > " + answer.solution).c_str());
        //system(("/usr/local/bin/kissat --time=86400 " + this->modelPath + " > " + answer.solution).c_str());
        //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + answer.solution).c_str());

        answer.status = parseSolverOutput(answer.solution, this->xCounter - 1, answer.assignment);
        if (answer.status == SplitStatus::SAT && !witnessSatisfies(this->modelPath, answer.assignment))
            throw std::runtime_error("split-count: SAT witness does not satisfy " + this->modelPath +
                                     " (check the solver output format of " + answer.solution + ")");

        queries << label << " " << statusText(answer.status);
        if (matsuiConstraints) queries << " matsui " << matsuiConstraints;
        queries << "\n";
        queries.flush();
        std::cout << "[split-count] round " << this->currentRound << " " << label << " : "
                  << statusText(answer.status) << std::endl;
        return answer;
    };

    auto valueOf = [&](const SplitAnswer &answer) {
        long long value = 0;
        for (size_t i = 0; i < this->dp_weight.size(); ++i)
            if (answer.assignment.at(static_cast<size_t>(this->dp_weight[i])))
                value += this->dp_weight_value[i];
        return value;
    };
    auto integerCount = [&](const SplitAnswer &answer) {
        int count = 0;
        for (int literal : groups.front().literals) count += answer.assignment.at(static_cast<size_t>(literal));
        return count;
    };

    // ---------------------------------------------------------------- search
    std::string status = "UNKNOWN";
    long long best = -1, lowerBound = 0;
    SplitAnswer bestAnswer;
    auto accept = [&](const SplitAnswer &answer, long long value) {
        best = value;
        bestAnswer = answer;
    };
    // returns true when an evaluation witness under the bound is found
    auto consider = [&](const SplitAnswer &answer) {
        const long long value = valueOf(answer);
        if (evaluationMode) {
            if (value > evaluationBound) return false;
            accept(answer, value);
            status = "SAT";
            return true;
        }
        if (best < 0 || value < best) accept(answer, value);
        return false;
    };

    long long fractionMax = 0;
    for (size_t g = 1; g < groups.size(); ++g)
        fractionMax += static_cast<long long>(groups[g].weight) * groups[g].literals.size();

    bool finished = false;
    int low = 0, high = static_cast<int>(groups.front().literals.size());
    if (knownLower > fractionMax)
        low = static_cast<int>(std::min<long long>(high, (knownLower - fractionMax + this->weightScale - 1) / this->weightScale));
    if (evaluationMode)
        high = static_cast<int>(std::min<long long>(high, evaluationBound < 0 ? -1 : evaluationBound / this->weightScale));

    // Phase 1: minimum number of integer bits.
    SplitAnswer first = query({high});
    if (first.status != SplitStatus::SAT) {
        status = statusText(first.status);
        finished = true;
    } else if (consider(first)) {
        finished = true;
    } else {
        high = std::min(high, integerCount(first));
        while (low < high) {
            const int mid = low + (high - low) / 2;
            SplitAnswer answer = query({mid});
            if (answer.status == SplitStatus::SAT) {
                if (consider(answer)) { finished = true; break; }
                high = integerCount(answer);
            } else if (answer.status == SplitStatus::UNSAT) {
                low = mid + 1;
            } else {
                status = "UNKNOWN";
                finished = true;
                break;
            }
        }
    }
    if (!finished && evaluationMode && low > high) { status = "UNSAT"; finished = true; }
    if (!finished) lowerBound = static_cast<long long>(low) * this->weightScale;

    // Phase 2: count profiles in increasing total weight. The union of the
    // count bounds of all profiles costing <= B is exactly "weight <= B".
    if (!finished) {
        struct Profile { long long cost; std::vector<int> counts; size_t last; };
        auto moreExpensive = [](const Profile &a, const Profile &b) {
            if (a.cost != b.cost) return a.cost > b.cost;
            return a.counts > b.counts;
        };
        std::priority_queue<Profile, std::vector<Profile>, decltype(moreExpensive)> pending(moreExpensive);
        const long long limit = evaluationMode ? evaluationBound : best - 1;
        if (lowerBound <= limit) {
            std::vector<int> counts(groups.size(), 0);
            counts.front() = low;
            pending.push({lowerBound, std::move(counts), 0});
        }
        bool found = false;
        while (!pending.empty()) {
            Profile current = pending.top();
            pending.pop();
            lowerBound = current.cost;
            if (current.cost >= knownLower) {   // cheaper profiles are refuted by the shorter rounds
                SplitAnswer answer = query(current.counts);
                if (answer.status == SplitStatus::UNKNOWN) { status = "UNKNOWN"; found = true; break; }
                if (answer.status == SplitStatus::SAT) {
                    const long long value = valueOf(answer);
                    if (value != current.cost)
                        std::cout << "[split-count] warning: witness weight " << splitWeightText(value)
                                  << " differs from the profile cost " << splitWeightText(current.cost) << std::endl;
                    if (evaluationMode || best < 0 || value < best) accept(answer, value);
                    status = evaluationMode ? "SAT" : "OPTIMAL";
                    lowerBound = best;
                    found = true;
                    break;
                }
            }
            // increment the dimensions in order so that every profile is queued once
            for (size_t i = current.last; i < groups.size(); ++i) {
                if (groups[i].weight > limit - current.cost ||
                    static_cast<size_t>(current.counts[i]) >= groups[i].literals.size()) continue;
                Profile next = current;
                ++next.counts[i];
                next.cost += groups[i].weight;
                next.last = i;
                pending.push(std::move(next));
            }
        }
        if (!found) {
            if (evaluationMode) {
                status = "UNSAT";
            } else {
                status = "OPTIMAL";
                lowerBound = best;
            }
        }
    }
    if (status == "OPTIMAL" && best >= 0) lowerBound = best;

    // ---------------------------------------------------------------- output
    const double seconds = std::chrono::duration<double>(SplitClock::now() - wallStart).count();
    this->timeTime = seconds;

    if (!bestAnswer.model.empty()) {
        std::filesystem::copy_file(bestAnswer.model, modelStem + "_model.cnf",
                                   std::filesystem::copy_options::overwrite_existing);
        std::filesystem::copy_file(bestAnswer.solution, resultStem + "_solution.out",
                                   std::filesystem::copy_options::overwrite_existing);

        // characteristic summary: input / output difference and weight per round
        std::ofstream dc(this->diffCharacteristicPath, std::ios::trunc);
        const auto bits = [&](const std::vector<int> &vars) {
            std::string text;
            for (int v : vars) text += bestAnswer.assignment.at(static_cast<size_t>(v)) ? '1' : '0';
            return text;
        };
        // entry 0 = cipher input difference, entry r = output difference of round r
        for (size_t j = 0; j < this->differentialCharacteristic.size(); ++j)
            dc << "state " << j << " : " << bits(this->differentialCharacteristic[j]) << "\n";
        size_t start = 0;
        for (size_t r = 0; r < roundEnds.size() && roundsAligned; ++r) {
            long long w = 0;
            for (size_t i = start; i < roundEnds[r]; ++i)
                if (bestAnswer.assignment.at(static_cast<size_t>(this->dp_weight[i]))) w += this->dp_weight_value[i];
            dc << "round " << r + 1 << " weight : " << splitWeightText(w) << "\n";
            start = roundEnds[r];
        }
        dc << "total weight : " << splitWeightText(best) << " (scaled " << best << " / " << this->weightScale << ")\n";
        if (this->splitApproximate)
            dc << "note : non power-of-two DDT entries are truncated to " << this->splitPrecision
               << " decimals, 2^(-weight) is an upper bound of the probability\n";
    }

    queries << "status " << status << "\nobjective " << splitWeightText(best)
            << "\nlower_bound " << splitWeightText(lowerBound)
            << "\nobjective_scaled " << best << "\nlower_bound_scaled " << lowerBound
            << "\nqueries " << sequence << "\nseconds " << seconds << "\n";
    queries.close();

    std::cout << "[split-count] round " << this->currentRound << " status " << status
              << ", objective " << splitWeightText(best) << ", lower bound " << splitWeightText(lowerBound)
              << ", queries " << sequence << ", time " << seconds << "s" << std::endl;

    if (evaluationMode) {
        if (status == "UNSAT") {
            this->securityFlag = true;
            this->securityRoundNumBound = this->currentRound;
            std::cout << "\n****************************************************************" << std::endl;
            std::cout << "the block cipher is security enough when the round number is : "
                      << this->currentRound << std::endl;
            std::cout << "****************************************************************\n" << std::endl;
        }
    } else {
        // MGR pushes countProbability (scaled units) into finalResults
        this->countProbability = static_cast<int>(status == "OPTIMAL" ? best : -1);
        if (status != "OPTIMAL")
            std::cout << "[split-count] warning: round " << this->currentRound
                      << " was not solved to optimality" << std::endl;
    }
}
