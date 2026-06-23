//
// Created by ROG on 2024/9/25.
//
#include <differential/DiffSWSAT.h>

#include "differential/DiffSATcons.h"

extern std::map<std::string, std::vector<int>> allBox;
extern map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;

DiffSWSAT::DiffSWSAT(const vector<ProcedureHPtr> &procedureHs, std::string target)
        : procedureHs(procedureHs), target(move(target))  {
    this->Box = allBox;
    this->cipherName = ::cipherName;
}

void DiffSWSAT::MGR() {
    preprocess(pboxM, Ffm);

    this->satTime.clear();
    this->unsatTime.clear();

    this->finalResults.clear();
    this->finalClockTime.clear();
    this->finalTimeTime.clear();

    this->pathPrefix += target + "/";
    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix;
    system(("rm -rf " + this->modelPath + "*").c_str());
    this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix;
    system(("rm -rf " + this->resultsPath + "*").c_str());
    this->diffCharacteristicPath = this->pathPrefix + "differentialCharacteristics/" + this->pathSuffix;
    system(("mkdir -p " + this->modelPath).c_str());
    system(("mkdir -p " + this->resultsPath).c_str());
    system(("mkdir -p " + this->diffCharacteristicPath).c_str());
    this->finalResultsPath = this->resultsPath + this->cipherName + "_FinalResults.txt";
    system(("touch " + this->finalResultsPath).c_str());

    for (int i = this->startRound; i <= endRound; ++i) {
        if (this->securityFlag)
            break;

        this->currentRound = i;
        std::cout << "\n **************** CURRENT MAX ROUOND : " << this->currentRound << "  **************** \n" << std::endl;
        //this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_model.cnf";
        //this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_results.txt";
        //system(("touch " + this->modelPath).c_str());
        system(("touch " + this->resultsPath).c_str());
        this->diffCharacteristicPath = this->pathPrefix + "differentialCharacteristics/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_differential_characteristic.txt";
        system(("touch " + this->diffCharacteristicPath).c_str());

        //system(("rm " + this->modelPath).c_str());


        if (this->target == "cryptanalysis") {
            vector<double> finalTotalRoundClockTime;
            vector<double> finalTotalRoundTimeTime;
            clock_t startTime, endTime;
            startTime = clock();
            //time_t star_time = 0, end_time;
            //star_time = time(NULL);


            if (this->solverch == "maxsat") {
                solver_maxsat();
            } else if (this->solverch == "unsat") {
                solver_unsat();
            } else if (this->solverch == "bs") {
                solver_BS();
            } else if (this->solverch == "incre") {
                solver_incre();
            }else {
                solver();
            }

            endTime = clock();
            //end_time = time(NULL);
            double clockTime = (double)(endTime - startTime) / CLOCKS_PER_SEC;
            //double timeTime = difftime( end_time, star_time);
            finalTotalRoundClockTime.push_back(clockTime);
            finalTotalRoundTimeTime.push_back(timeTime);


            if (this->solverch == "unsat") {
                this->finalResults.push_back(activesbox < 0 ? 0 :activesbox + 1);
            } else {
                this->finalResults.push_back(activesbox);
            }
            this->finalClockTime.push_back(clockTime);
            this->finalTimeTime.push_back(timeTime);




        }

        // else if (this->target == "evaluation")
        //     evaluation();
        else
            assert(false);


        std::ofstream fResults(this->finalResultsPath, std::ios::trunc);
        if (!fResults){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            if (this->target == "cryptanalysis") {
                fResults << " ***************** FINAL RESULTS ***************** \n\n";
                for (int j = 0; j < this->finalResults.size(); ++j) {
                    fResults << "Results Of " << j + 1 << " Rounds : \n";
                    fResults << "\tObj : " << this->finalResults[j] << "\n";
                    fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                    fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";

                    if (this->solverch == "unsat" || this->solverch == "bs") {
                        fResults << "per_sat_time " ;
                        for (int k = 0; k < this->satTime[j].size(); ++k) {
                            fResults << satTime[j][k] << " ";
                        }
                        fResults << "\n\n";
                    }
                    if (this->solverch == "sat" || this->solverch == "bs"){
                        fResults << "per_unsat_time " ;
                        for (int k = 0; k < this->unsatTime[j].size(); ++k) {
                            fResults << unsatTime[j][k] << " ";
                        }
                        fResults << "\n\n";
                    }
                }
                fResults << " ***************** FINAL RESULTS ***************** \n";
            }
        }

        this->tanNameMxIndex.clear();
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();
        this->dCounter = 1;
        this->ACounter = 1;
        this->clauseCounter = 0;
        this->differentialCharacteristic.clear();
        this->roundSboxIndexSave.clear();
        this->sboxFindFlag = false;
        this->sboxIndexSave.clear();
        this->auxiliary_var_u.clear();
        //this->activesbox++;

        if (this->solverch == "unsat") {
            activesbox = activesbox < 0 ? 0 :activesbox + 1;
            activesbox += sboxRoundNum;
        }


    }
    if (target == "cryptanalysis") {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i) {
            std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
            std::cout << "\tObj : " << this->finalResults[i] << std::endl;
            std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
            std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
            if (this->solverch == "unsat" || this->solverch == "bs") {
                std::cout << "per_sat_time " ;
                for (int k = 0; k < this->satTime[i].size(); ++k) {
                    std::cout << satTime[i][k] << " ";
                }
                std::cout << std::endl << std::endl;
            }
           if (this->solverch == "sat" || this->solverch == "bs"){
                std::cout << "per_unsat_time " ;
                for (int k = 0; k < this->unsatTime[i].size(); ++k) {
                    std::cout << unsatTime[i][k] << " ";
                }
                std::cout << std::endl << std::endl;
            }
        }
        std::cout << " ***************** FINAL RESULTS ***************** \n" << std::endl;
    }

}


void DiffSWSAT::cryptanalysis() {
    programGenModel();

}

void DiffSWSAT::solver_incre() {
    auto start_time = std::chrono::high_resolution_clock::now();

    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                      "_round_model_" + std::to_string(this->activesbox) + ".cnf";
    system(("touch " + this->modelPath).c_str());
    system(("rm " + this->modelPath).c_str());

    cryptanalysis();

    int n;
    int num;
    vector<int> n_bool;
    std::vector<vector<int> > auxiliary_var_u_n;

    num = activesbox;
    n = sboxIndexSave.size();
    for (int i = 0; i < sboxIndexSave.size() ; i++) {
        auxiliary_var_u.push_back(vector<int>());
        for (int j = 0; j < sboxIndexSave.size() ; j++) {
            auxiliary_var_u[i].push_back(ACounter);
            ACounter++;
        }
    }
    DiffSATcons::SequentialEncoding_incre(this->modelPath, sboxIndexSave, auxiliary_var_u, sboxIndexSave.size(), sboxIndexSave.size(),
                                    clauseCounter);

    //编码基数n，将基数n视为变量
    for (int i = 0; i < sboxIndexSave.size(); ++i) {
        n_bool.push_back(ACounter);
        ACounter++;
    }
    for (int i = 0; i < sboxIndexSave.size() ; i++) {
        auxiliary_var_u_n.push_back(vector<int>());
        for (int j = 0; j < sboxIndexSave.size() ; j++) {
            auxiliary_var_u_n[i].push_back(ACounter);
            ACounter++;
        }
    }
    DiffSATcons::SequentialEncoding_incre(this->modelPath, n_bool, auxiliary_var_u_n, sboxIndexSave.size(), sboxIndexSave.size(),
                                    clauseCounter);

    std::ofstream scons(this->modelPath, std::ios::app);

    for (int i = 0; i < sboxIndexSave.size(); i++) {
        scons << "-" << auxiliary_var_u[sboxIndexSave.size() - 1][i] << " " << auxiliary_var_u_n[sboxIndexSave.size() - 1][i] <<
                " 0\n";
        clauseCounter++;
    }
    /*scons << "-" << AtoSbox[AtoSbox.size() - 1] << " " << n_bool[AtoSbox.size() - 1] <<
                " 0\n";
    clauseCounter++;*/

    scons.close();
    std::ifstream file;
    file.open(this->modelPath);
    std::string model, line;
    while (getline(file, line)) { model += line + "\n"; }
    file.close();

    if (model != "") {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target) {
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            target << "p cnf " << ACounter - 1 << " " << clauseCounter + 1 << "\n";
            for (int i = 0; i < this->blockSize; ++i) {
                if (i != this->blockSize - 1) {
                    target << i + 1 << " ";
                }
            }
            target << this->blockSize << " 0\n";
            target << model;
            target.close();
        }
    }

    //int varnum;
    CaDiCaL::Solver solver;

    // 1. 加载基础CNF文件
    auto base_clauses = read_cnf(this->modelPath);
    for (const auto &clause: base_clauses) {
        for (int lit: clause)
            solver.add(lit);
        solver.add(0); // 子句结束
    }


    for (int i = 0;i < n; i++) {
        solver.assume(-n_bool[i]);
    }

    while (solver.solve() != 10) {
        for (int i = 0;i < n; i++) {
            if (i <= num ) {
                solver.assume(n_bool[i]);
            }else
                solver.assume(-n_bool[i]);
        }
        num++;
    }

    activesbox = num;


    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;

}

void DiffSWSAT::solver() {
    bool flagsat = false;
    auto start_time = std::chrono::high_resolution_clock::now();
    while (!flagsat) {

        auto s_time = std::chrono::high_resolution_clock::now();

        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_active" + std::to_string(this->activesbox) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        for (int i = 0; i < sboxIndexSave.size() - 1; i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < activesbox; j++) {
                auxiliary_var_u[i].push_back(ACounter);
                ACounter++;
            }
        }

        DiffSATcons::SequentialEncoding(this->modelPath, sboxIndexSave, auxiliary_var_u, sboxIndexSave.size(),
                                        activesbox, clauseCounter);



       //边界条件
         if (this->speedup2) {
             //case1
             int num = 0;
             int e2;
             for (int i = 0; i < this->finalResults.size(); ++i) {
                 // 把第 i 轮的 S-box 数量累加进去
                 num += this->roundSboxIndexSave[i].size();
                 e2 = sboxIndexSave.size() - num;

                 int m = activesbox - this->finalResults[i];

                 DiffSATcons::BoundingConditionCase1(
                     this->modelPath,
                     sboxIndexSave,
                     auxiliary_var_u,
                     e2,
                     m,
                     clauseCounter
                 );
             }

             //case3
             int prefixNum = 0;

             for (int i = 0; i < this->finalResults.size(); ++i) {
                 prefixNum += this->roundSboxIndexSave[i].size();

                 int e1 = prefixNum;
                 int m = activesbox - this->finalResults[i];

                 DiffSATcons::BoundingConditionCase3(
                     this->modelPath,
                     sboxIndexSave,
                     auxiliary_var_u,
                     e1,
                     m,
                     activesbox,
                     clauseCounter
                 );
             }

             // ----------------------------
             // Case2:
             // sum_{e1}^{e2-1} x_i <= m
             //
             // 左边排除若干轮，右边也排除若干轮，
             // 中间区间最多只能有：
             // activesbox - leftBound - rightBound
             // 个 active S-box
             // ----------------------------
             int n = this->sboxIndexSave.size();
             int boundNum = this->finalResults.size();
             std::vector<int> prefixCount(boundNum, 0);
             std::vector<int> suffixCount(boundNum, 0);

             int tmp = 0;
             for (int i = 0; i < boundNum; ++i) {
                 tmp += this->roundSboxIndexSave[i].size();
                 suffixCount[i] = tmp;
             }

             tmp = 0;
             for (int i = 0; i < boundNum; ++i) {
                 int roundIndex = boundNum - 1 - i;
                 tmp += this->roundSboxIndexSave[roundIndex].size();
                 prefixCount[i] = tmp;
             }

             for (int left = 0; left < boundNum; ++left) {
                 int e1 = prefixCount[left];
                 int leftBound = this->finalResults[left];

                 for (int right = 0; right < boundNum; ++right) {
                     int e2 = n - suffixCount[right];
                     int rightBound = this->finalResults[right];

                     if (e1 <= 0) {
                         continue;
                     }

                     if (e2 >= n) {
                         continue;
                     }

                     if (e1 >= e2) {
                         continue;
                     }

                     int m = activesbox - leftBound - rightBound;

                     DiffSATcons::BoundingConditionCase2(
                         this->modelPath,
                         sboxIndexSave,
                         auxiliary_var_u,
                         e1,
                         e2,
                         m,
                         activesbox,
                         clauseCounter
                     );
                 }
             }
         }


        std::ifstream file;
        file.open(this->modelPath);
        std::string model, line;
        while (getline(file, line)) { model += line + "\n"; }
        file.close();

        if (model != "") {
            std::ofstream target(this->modelPath, std::ios::trunc);
            if (!target) {
                std::cout << "Wrong file path ! " << std::endl;
            } else {
                target << "p cnf " << ACounter - 1 << " " << clauseCounter + 1 << "\n";
                for (int i = 0; i < this->blockSize; ++i) {
                    if (i != this->blockSize - 1) {
                        target << i + 1 << " ";
                    }
                }
                target << this->blockSize << " 0\n";
                target << model;
                target.close();
            }
        }
        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "-Active" + std::to_string(activesbox) +
                                 "-solution.out";

        //cadical求解器
        // std::string command = "/usr/local/bin/kissat --time=86400 " + this->modelPath + " > " + rasolution;

        //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());
        //system(("/usr/local/bin/glucose-syrup -nthreads=16 -model " + this->modelPath + " > " + rasolution).c_str());

        //mallob
        system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 " + " > " + rasolution).c_str());

        // //kissat求解器
        // /*system(("/usr/bin/kissat " + this->modelPath + " > " + rasolution).c_str());*/



        std::string solutionout = this->pathPrefix + "results/" + this->pathSuffix + "SatSolution.out";
        std::string unsolutionout = this->pathPrefix + "results/" + this->pathSuffix + "UnsatSolution.out";
        system(("> " + solutionout).c_str());
        system(("> " + unsolutionout).c_str());
        //提取结果
        system(("sed -n '/s SATISFIABLE/p' " + rasolution + " > " + solutionout).c_str());
        system(("sed -n '/s UNSATISFIABLE/p' " + rasolution + " > " + unsolutionout).c_str());
        std::ifstream satsol, unsatsol;
        satsol.open(solutionout);
        unsatsol.open(unsolutionout);


        while (getline(satsol, ls)) { satresult += ls + "\n"; }
        while (getline(unsatsol, unls)) { unsatresult += unls + "\n"; }

        satsol.close();
        unsatsol.close();

        auto e_time = std::chrono::high_resolution_clock::now();
        auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
        double tTime = (double) dur / 1000;


        if (satresult.length() == 0 && unsatresult.length() > 0) {

            this->roundUnsatTime.push_back(tTime);

            flagsat = false;
            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();
            this->dCounter = 1;
            this->ACounter = 1;
            this->clauseCounter = 0;
            this->differentialCharacteristic.clear();
            this->roundSboxIndexSave.clear();
            this->sboxFindFlag = false;
            this->sboxIndexSave.clear();
            this->auxiliary_var_u.clear();
            activesbox++;
        } else if (satresult.length() > 0 && unsatresult.length() == 0) {
            this->roundUnsatTime.push_back(tTime);

            this->unsatTime.push_back(roundUnsatTime);

            roundUnsatTime.clear();

            flagsat = true;
        }
    }
    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
}

void DiffSWSAT::solver_BS() {
    if (currentRound == 1 || currentRound == 2 && this->cipherName == "AES_128_128") {
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(activesbox) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        sboxRoundNum = sboxIndexSave.size();

        this->tanNameMxIndex.clear();
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();

        this->sboxIndexSave.clear();
        this->clauseCounter = 0;

        this->ACounter = 1;

    }

    as_low = activesbox;

    as_high = activesbox + sboxRoundNum;

    auto start_time = std::chrono::high_resolution_clock::now();

    while (as_low <= as_high) {

        auto s_time = std::chrono::high_resolution_clock::now();

        int as_mid = as_low + (as_high - as_low) / 2;
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_active" + std::to_string(as_mid) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        for (int i = 0; i < sboxIndexSave.size() - 1; i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < as_mid; j++) {
                auxiliary_var_u[i].push_back(ACounter);
                ACounter++;
            }
        }

        DiffSATcons::SequentialEncoding(this->modelPath, sboxIndexSave, auxiliary_var_u, sboxIndexSave.size(),
                                        as_mid, clauseCounter);


        std::ifstream file;
        file.open(this->modelPath);
        std::string model, line;
        while (getline(file, line)) { model += line + "\n"; }
        file.close();

        if (model != "") {
            std::ofstream target(this->modelPath, std::ios::trunc);
            if (!target) {
                std::cout << "Wrong file path ! " << std::endl;
            } else {
                target << "p cnf " << ACounter - 1 << " " << clauseCounter + 1 << "\n";
                for (int i = 0; i < this->blockSize; ++i) {
                    if (i != this->blockSize - 1) {
                        target << i + 1 << " ";
                    }
                }
                target << this->blockSize << " 0\n";
                target << model;
                target.close();
            }
        }

        //边界条件
        // if (this->speedup2) {
        //     //case1
        //     int num = 0;
        //     int e2;
        //     for (int i = 0; i < this->finalResults.size(); ++i) {
        //         // 把第 i 轮的 S-box 数量累加进去
        //         num += this->roundSboxIndexSave[i].size();
        //         e2 = sboxIndexSave.size() - num;
        //
        //         int m = as_mid - this->finalResults[i];
        //
        //         DiffSATcons::BoundingConditionCase1(
        //             this->modelPath,
        //             sboxIndexSave,
        //             auxiliary_var_u,
        //             e2,
        //             m,
        //             clauseCounter
        //         );
        //     }
        //
        //     //case3
        //     int prefixNum = 0;
        //
        //     for (int i = 0; i < this->finalResults.size(); ++i) {
        //         prefixNum += this->roundSboxIndexSave[i].size();
        //
        //         int e1 = prefixNum;
        //         int m = as_mid - this->finalResults[i];
        //
        //         DiffSATcons::BoundingConditionCase3(
        //             this->modelPath,
        //             sboxIndexSave,
        //             auxiliary_var_u,
        //             e1,
        //             m,
        //             as_mid,
        //             clauseCounter
        //         );
        //     }
        //
        //     // ----------------------------
        //     // Case2:
        //     // sum_{e1}^{e2-1} x_i <= m
        //     //
        //     // 左边排除若干轮，右边也排除若干轮，
        //     // 中间区间最多只能有：
        //     // as_mid - leftBound - rightBound
        //     // 个 active S-box
        //     // ----------------------------
        //     int n = this->sboxIndexSave.size();
        //     int boundNum = this->finalResults.size();
        //     std::vector<int> prefixCount(boundNum, 0);
        //     std::vector<int> suffixCount(boundNum, 0);
        //
        //     int tmp = 0;
        //     for (int i = 0; i < boundNum; ++i) {
        //         tmp += this->roundSboxIndexSave[i].size();
        //         suffixCount[i] = tmp;
        //     }
        //
        //     tmp = 0;
        //     for (int i = 0; i < boundNum; ++i) {
        //         int roundIndex = boundNum - 1 - i;
        //         tmp += this->roundSboxIndexSave[roundIndex].size();
        //         prefixCount[i] = tmp;
        //     }
        //
        //     for (int left = 0; left < boundNum; ++left) {
        //         int e1 = prefixCount[left];
        //         int leftBound = this->finalResults[left];
        //
        //         for (int right = 0; right < boundNum; ++right) {
        //             int e2 = n - suffixCount[right];
        //             int rightBound = this->finalResults[right];
        //
        //             if (e1 <= 0) {
        //                 continue;
        //             }
        //
        //             if (e2 >= n) {
        //                 continue;
        //             }
        //
        //             if (e1 >= e2) {
        //                 continue;
        //             }
        //
        //             int m = as_mid - leftBound - rightBound;
        //
        //             DiffSATcons::BoundingConditionCase2(
        //                 this->modelPath,
        //                 sboxIndexSave,
        //                 auxiliary_var_u,
        //                 e1,
        //                 e2,
        //                 m,
        //                 as_mid,
        //                 clauseCounter
        //             );
        //         }
        //     }
        // }


        //边界条件

        PB2CNF pb2cnf;
        vector<int64_t> weights;
        vector<int32_t> literals;
        vector<vector<int32_t> > formula;

        std::ofstream target(this->modelPath, std::ios::app);
        // for (int i = 0; i < this->roundSboxIndexSave.size(); ++i) {
        //     //todo 为什么j要这样循环啊
        //     for (int j = this->roundSboxIndexSave.size() - i - 1; j < this->roundSboxIndexSave.size(); ++j) {
        //         for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
        //             weights.push_back(1);
        //             literals.push_back(roundSboxIndexSave[j][k]);
        //         }
        //     }
        //     ACounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, ACounter) + 1;
        // }
        // for (const auto &clause: formula) {
        //     for (int32_t lit: clause) target << lit << " ";
        //     target << "0\n";
        //     clauseCounter++;
        // }
        // weights.clear();
        // literals.clear();
        // 第二组约束
        for (int i = 0; i < this->finalResults.size(); ++i) {
            //todo 为什么j要这样循环啊
            for (int j = 0; j < i + 1; ++j) {
                for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
                    weights.push_back(1);
                    literals.push_back(roundSboxIndexSave[j][k]);
                }
            }
            ACounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, ACounter) + 1;
        }
        for (const auto &clause: formula) {
            for (int32_t lit: clause) target << lit << " ";
            target << "0\n";
            clauseCounter++;
        }
        weights.clear();
        literals.clear();
        target.close();


        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "-Active" + std::to_string(as_mid) +
                                 "-solution.out";

        //cadical求解器
        //std::string command = "/home/oybb/Desktop/cadical/build/cadical " + this->modelPath + " > " + rasolution;

        //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());
        //system(("/usr/local/bin/glucose-syrup -nthreads=16 " + this->modelPath + " > " + rasolution).c_str());

        //mallob
        system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 " + " > " + rasolution).c_str());
        //kissat求解器
        /*system(("/usr/bin/kissat " + this->modelPath + " > " + rasolution).c_str());*/
        std::string solutionout = this->pathPrefix + "results/" + this->pathSuffix + "SatSolution.out";
        std::string unsolutionout = this->pathPrefix + "results/" + this->pathSuffix + "UnsatSolution.out";
        system(("> " + solutionout).c_str());
        system(("> " + unsolutionout).c_str());
        //提取结果
        system(("sed -n '/s SATISFIABLE/p' " + rasolution + " > " + solutionout).c_str());
        system(("sed -n '/s UNSATISFIABLE/p' " + rasolution + " > " + unsolutionout).c_str());
        std::ifstream satsol, unsatsol;
        satsol.open(solutionout);
        unsatsol.open(unsolutionout);

        while (getline(satsol, ls)) { satresult += ls + "\n"; }
        while (getline(unsatsol, unls)) { unsatresult += unls + "\n"; }

        satsol.close();
        unsatsol.close();

        auto e_time = std::chrono::high_resolution_clock::now();
        auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
        double tTime = (double) dur / 1000;

        if (satresult.length() == 0 && unsatresult.length() > 0) {

            this->roundUnsatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();
            this->dCounter = 1;
            this->ACounter = 1;

            //向右搜索
            as_low = as_mid + 1 ;

            this->clauseCounter = 0;
            this->differentialCharacteristic.clear();
            this->roundSboxIndexSave.clear();
            this->sboxFindFlag = false;
            this->sboxIndexSave.clear();
            this->auxiliary_var_u.clear();

        } else if (satresult.length() > 0 && unsatresult.length() == 0) {

            this->roundSatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();
            this->dCounter = 1;
            this->ACounter = 1;

            //向左搜索
            activesbox = as_mid;
            as_high = as_mid - 1 ;

            this->clauseCounter = 0;
            this->differentialCharacteristic.clear();
            this->roundSboxIndexSave.clear();
            this->sboxFindFlag = false;
            this->sboxIndexSave.clear();
            this->auxiliary_var_u.clear();
        }
    }
    this->satTime.push_back(this->roundSatTime);
    this->roundSatTime.clear();

    this->unsatTime.push_back(this->roundUnsatTime);
    this->roundUnsatTime.clear();

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
}

void DiffSWSAT::solver_maxsat() {
    auto start_time = std::chrono::high_resolution_clock::now();
     this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_"  + ".wcnf";
    system(("touch " + this->modelPath).c_str());
    system(("rm " + this->modelPath).c_str());

    cryptanalysis();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model, line;
    while (getline(file, line)) {
        model += "h " + line + "\n";  // 在每一行前面加上 "h "
    }
    file.close();

    if (model != "") {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target) {
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            target << "h ";
            //target << "p cnf " << xCounter - 1 << " " << clauseCounter + 1 << "\n";
            for (int i = 0; i < this->blockSize; ++i) {

                if (i != this->blockSize - 1) {
                    target << i + 1 << " ";
                }
            }
            target << this->blockSize << " 0\n";
            target << model;

            for (int i = 0; i < sboxIndexSave.size(); i++) {
                target << "1 -" << sboxIndexSave[i] << " 0\n";
            }
        }


        target.close();

    }


    std::string satresult, ls, unsatresult, unls;
    std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                             std::to_string(this->currentRound) + "-solution.out";
    std::string command = "/home/ouyang/WMaxCDCL2024/bin/wmaxcdcl_static " + this->modelPath + " > " + rasolution;


    system(("/home/ouyang/WMaxCDCL2024/bin/starexec_run_wmaxcdcl-openwbo1200 " + this->modelPath + " > " + rasolution).c_str());
    std::string oline = this->pathPrefix + "results/" + this->pathSuffix + "oline.out";
    std::string sline = this->pathPrefix + "results/" + this->pathSuffix + "sline.out";
    system(("> " + oline).c_str());
    system(("> " + sline).c_str());
    //提取结果
    system(("sed -n '/^o /p' " + rasolution + " > " + oline).c_str());
    system(("sed -n '/^s /p' " + rasolution + " > " + sline).c_str());



    std::ifstream olineFile(oline);


    std::string ooline;

    std::string lastLine; // 用于存储最后一行内容

    // 逐行读取文件
    while (getline(olineFile, ooline)) {
        if (ooline.find("o ") == 0) {  // 检查是否以 "o " 开头
            lastLine = ooline;  // 更新最后一行内容
        }
    }

    // 提取最后一行的整数部分
    if (!lastLine.empty()) {
        std::stringstream ss(lastLine);
        std::string prefix;
        int number;
        ss >> prefix >> number;  // 从行中提取前缀和整数
        activesbox = number;    // 将整数赋值给 activesbox
    }

    olineFile.close();

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
}

void DiffSWSAT::solver_unsat() {
    bool flagsat = false;

    int num = 0;
    auto start_time = std::chrono::high_resolution_clock::now();
     while (!flagsat) {

         auto s_time = std::chrono::high_resolution_clock::now();

         this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                           "_round_model_active" + std::to_string(this->activesbox) + ".cnf";
         system(("touch " + this->modelPath).c_str());
         system(("rm " + this->modelPath).c_str());

         cryptanalysis();


         if (currentRound == 1 && num == 0 || currentRound == 2 && this->cipherName == "AES_128_128" && num == 0) {
             activesbox = sboxIndexSave.size();
             sboxRoundNum = sboxIndexSave.size();
         }


         for (int i = 0; i < sboxIndexSave.size() - 1; i++) {
             auxiliary_var_u.push_back(vector<int>());
             for (int j = 0; j < activesbox; j++) {
                 auxiliary_var_u[i].push_back(ACounter);
                 ACounter++;
             }
         }

         DiffSATcons::SequentialEncoding(this->modelPath, sboxIndexSave, auxiliary_var_u, sboxIndexSave.size(),
                                         activesbox, clauseCounter);


         //边界条件
         if (this->speedup2) {
             //case1
             int num = 0;
             int e2;
             for (int i = 0; i < this->finalResults.size(); ++i) {
                 // 把第 i 轮的 S-box 数量累加进去
                 num += this->roundSboxIndexSave[i].size();
                 e2 = sboxIndexSave.size() - num;

                 int m = activesbox - this->finalResults[i];

                 DiffSATcons::BoundingConditionCase1(
                     this->modelPath,
                     sboxIndexSave,
                     auxiliary_var_u,
                     e2,
                     m,
                     clauseCounter
                 );
             }

             //case3
             int prefixNum = 0;

             for (int i = 0; i < this->finalResults.size(); ++i) {
                 prefixNum += this->roundSboxIndexSave[i].size();

                 int e1 = prefixNum;
                 int m = activesbox - this->finalResults[i];

                 DiffSATcons::BoundingConditionCase3(
                     this->modelPath,
                     sboxIndexSave,
                     auxiliary_var_u,
                     e1,
                     m,
                     activesbox,
                     clauseCounter
                 );
             }

             // ----------------------------
             // Case2:
             // sum_{e1}^{e2-1} x_i <= m
             //
             // 左边排除若干轮，右边也排除若干轮，
             // 中间区间最多只能有：
             // activesbox - leftBound - rightBound
             // 个 active S-box
             // ----------------------------
             int n = this->sboxIndexSave.size();
             int boundNum = this->finalResults.size();
             std::vector<int> prefixCount(boundNum, 0);
             std::vector<int> suffixCount(boundNum, 0);

             int tmp = 0;
             for (int i = 0; i < boundNum; ++i) {
                 tmp += this->roundSboxIndexSave[i].size();
                 suffixCount[i] = tmp;
             }

             tmp = 0;
             for (int i = 0; i < boundNum; ++i) {
                 int roundIndex = boundNum - 1 - i;
                 tmp += this->roundSboxIndexSave[roundIndex].size();
                 prefixCount[i] = tmp;
             }

             for (int left = 0; left < boundNum; ++left) {
                 int e1 = prefixCount[left];
                 int leftBound = this->finalResults[left];

                 for (int right = 0; right < boundNum; ++right) {
                     int e2 = n - suffixCount[right];
                     int rightBound = this->finalResults[right];

                     if (e1 <= 0) {
                         continue;
                     }

                     if (e2 >= n) {
                         continue;
                     }

                     if (e1 >= e2) {
                         continue;
                     }

                     int m = activesbox - leftBound - rightBound;

                     DiffSATcons::BoundingConditionCase2(
                         this->modelPath,
                         sboxIndexSave,
                         auxiliary_var_u,
                         e1,
                         e2,
                         m,
                         activesbox,
                         clauseCounter
                     );
                 }
             }
         }

         std::ifstream file;
         file.open(this->modelPath);
         std::string model, line;
         while (getline(file, line)) { model += line + "\n"; }
         file.close();

         if (model != "") {
             std::ofstream target(this->modelPath, std::ios::trunc);
             if (!target) {
                 std::cout << "Wrong file path ! " << std::endl;
             } else {
                 target << "p cnf " << ACounter - 1 << " " << clauseCounter + 1 << "\n";
                 for (int i = 0; i < this->blockSize; ++i) {
                     if (i != this->blockSize - 1) {
                         target << i + 1 << " ";
                     }
                 }
                 target << this->blockSize << " 0\n";
                 target << model;
                 target.close();
             }
         }
         std::string satresult, ls, unsatresult, unls;
         std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                  std::to_string(this->currentRound) + "-Active" + std::to_string(activesbox) +
                                  "-solution.out";

         //cadical求解器
         //std::string command = "/home/oybb/Desktop/cadical/build/cadical " + this->modelPath + " > " + rasolution;

         //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());

         //system(("/usr/local/bin/glucose-syrup -nthreads=16 -model " + this->modelPath + " > " + rasolution).c_str());

         //mallob
         system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 -q " + "-s2f=" + rasolution).c_str());

         //kissat求解器
         /*system(("/usr/bin/kissat " + this->modelPath + " > " + rasolution).c_str());*/
         std::string solutionout = this->pathPrefix + "results/" + this->pathSuffix + "SatSolution.out";
         std::string unsolutionout = this->pathPrefix + "results/" + this->pathSuffix + "UnsatSolution.out";
         system(("> " + solutionout).c_str());
         system(("> " + unsolutionout).c_str());
         //提取结果
         system(("sed -n '/s SATISFIABLE/p' " + rasolution + " > " + solutionout).c_str());
         system(("sed -n '/s UNSATISFIABLE/p' " + rasolution + " > " + unsolutionout).c_str());
         std::ifstream satsol, unsatsol;
         satsol.open(solutionout);
         unsatsol.open(unsolutionout);

         while (getline(satsol, ls)) { satresult += ls + "\n"; }
         while (getline(unsatsol, unls)) { unsatresult += unls + "\n"; }

         satsol.close();
         unsatsol.close();

         auto e_time = std::chrono::high_resolution_clock::now();
         auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
         double tTime = (double) dur / 1000;


         if (satresult.length() == 0 && unsatresult.length() > 0 || activesbox <= 0) {

             this->roundSatTime.push_back(tTime);

             this->satTime.push_back(this->roundSatTime);
             this->roundSatTime.clear();

             flagsat = true;
             if (unsatresult.length() == 0 && activesbox == 0) activesbox = -1;

         } else if (satresult.length() > 0 && unsatresult.length() == 0) {
             int  target;
             target = countTrueVarsInSolution(rasolution,sboxIndexSave);

             flagsat = false;

             this->roundSatTime.push_back(tTime);

             this->tanNameMxIndex.clear();
             this->rtnMxIndex.clear();
             this->rtnIdxSave.clear();
             this->dCounter = 1;
             this->ACounter = 1;
             this->clauseCounter = 0;
             this->differentialCharacteristic.clear();
             this->roundSboxIndexSave.clear();
             this->sboxFindFlag = false;

             this->sboxIndexSave.clear();
             this->auxiliary_var_u.clear();
             //向下搜索
             activesbox = min(target - 1,activesbox-1);

             //activesbox--;
             num++;
         }
     }
    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
}

void DiffSWSAT::programGenModel() {
    int roundCounter = this->currentRound;
    for (const auto& proc : this->procedureHs) {
        if (proc->getName() == "main") {
            std::string roundFuncId;
            bool newRoundFlag = false;
            int tempSizeCounter = 0;
            int roundFlag = false, modelCheckFlag = true;
            for (const auto& ele : proc->getBlock()) {
                if (ele->getLhs()->getNodeType() == UINT) {
                    newRoundFlag = true;
                    continue;
                }
                if (newRoundFlag and roundCounter > 0) {
                    if (ele->getNodeName() == "plaintext_push")
                        tempSizeCounter++;
                    if (ele->getOp() == ASTNode::CALL) {
                        this->blockSize = tempSizeCounter;
                        tempSizeCounter = 0;
                        roundFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
                        for (const auto& tproc : procedureHs) {
                            if (tproc->getName() == roundFuncId) {
                                roundFunctionGenModel(tproc);
                                roundFlag = true;
                                break;
                            }
                        }
                        newRoundFlag = false;
                        roundCounter--;
                    }
                }
                if (roundFlag and modelCheckFlag) {
                    std::ifstream file;
                    file.open(modelPath);
                    std::string model, line;
                    while (getline(file, line)) model = model + line + "\n";
                    file.close();
                    if (model == "") {
                        // initial for next round;
                        this->tanNameMxIndex.clear();
                        this->rtnMxIndex.clear();
                        this->rtnIdxSave.clear();
                        this->dCounter = 1;
                        this->ACounter = 1;
                        this->clauseCounter = 0;
                        roundFlag = false;
                        this->differentialCharacteristic.clear();
                        this->roundSboxIndexSave.clear();
                        this->sboxFindFlag = false;
                        this->sboxIndexSave.clear();
                    } else
                        modelCheckFlag = false;
                }
            }
            break;
        }
    }
}

void DiffSWSAT::roundFunctionGenModel(const ProcedureHPtr &procedureH) {
    std::string keyId = procedureH->getParameters().at(1).at(0)->getNodeName().substr(0, procedureH->getParameters().at(1).at(0)->getNodeName().find("0"));
    for (const auto & i : procedureH->getReturns()) {
        if (i->getNodeType() != NodeType::PARAMETER) {
            this->wordSize = Transformer::getNodeTypeSize(i->getNodeType());
            break;
        }
    }

     std::vector<int> currRoundSboxIndex;

    if (!this->rtnIdxSave.empty()) {
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
            this->tanNameMxIndex[procedureH->getParameters().at(2).at(i)->getNodeName()] = this->rtnIdxSave[i];
        this->rtnIdxSave.clear();
        this->rtnMxIndex.clear();
    } else {
        for (const auto & i : procedureH->getParameters().at(2)) {
            this->tanNameMxIndex[i->getNodeName()] = this->ACounter;
            this->ACounter++;
        }
        std::vector<int> inputC;
        for (int i = 1; i < this->ACounter; ++i) {
            inputC.push_back(i);
        }
        this->differentialCharacteristic.push_back(inputC);
    }

    bool functionCallFlag;
    for (int i = 0; i < procedureH->getBlock().size(); ++i) {
        functionCallFlag = false;
        ThreeAddressNodePtr ele = procedureH->getBlock().at(i);

        if (ele->getOp() == ASTNode::XOR) {
            if (ele->getLhs()->getNodeName().find(keyId) != std::string::npos or ele->getRhs()->getNodeName().find(keyId) != std::string::npos) {}
            else if (this->isConstant(ele->getLhs()) or this->isConstant(ele->getRhs())) {}
            else {
                functionCallFlag = true;
                XORGenModel(ele->getLhs(), ele->getRhs(), ele);
            }
        } else if (ele->getOp() == ASTNode::AND or ele->getOp() == ASTNode::OR) {
            functionCallFlag = true;
            ANDandORGenModel(ele->getLhs(), ele->getRhs(), ele);
        } else if (ele->getOp() == ASTNode::BOXOP) {
            if (ele->getLhs()->getNodeName().substr(0, 4) == "sbox") {
                sboxFindFlag = true;
            } else if (ele->getLhs()->getNodeName().substr(0, 4) == "pbox") {
                functionCallFlag = true;
                PboxGenModel(ele->getLhs(), ele->getRhs(), ele);
            }
        } else if (ele->getOp() == ASTNode::SYMBOLINDEX) {
            ThreeAddressNodePtr left = ele->getLhs();
            if (left->getOp() == ASTNode::FFTIMES) {
                if (left->getLhs()->getNodeName().substr(0, 5) == "pboxm") {
                    functionCallFlag = true;
                    std::vector<ThreeAddressNodePtr> output;
                    int pboxSize = pboxM[left->getLhs()->getNodeName()].size();
                    int outputNum = (int)sqrt(pboxSize);
                    while (outputNum > 0) {
                        output.push_back(ele);
                        i++;
                        if (i == procedureH->getBlock().size()) {
                            i--;
                            break;
                        } else {
                            ele = procedureH->getBlock().at(i);
                            left = ele->getLhs();
                            if (left != nullptr and left->getOp() == ASTNode::FFTIMES and
                                left->getLhs()->getNodeName().substr(0, 5) == "pboxm") {
                                outputNum--;
                                continue;
                            } else {
                                i--;
                                left = procedureH->getBlock().at(i)->getLhs();
                                break;
                            }
                        }
                    }
                    if (outputNum == 0)
                        i--;
                    left = procedureH->getBlock().at(i)->getLhs();
                     linearPermuteGenModel(left->getLhs(), left->getRhs(), output);
                } else
                    assert(false);
            }
        } else if (ele->getOp() == ASTNode::TOUINT) {}
        else if (ele->getOp() == ASTNode::INDEX) {}
        else if (ele->getOp() == ASTNode::ADD or ele->getOp() == ASTNode::MINUS) {
            functionCallFlag = true;
            std::string outputName = ele->getNodeName().substr(0, ele->getNodeName().find_last_of("_"));
            std::vector<ThreeAddressNodePtr> input1, input2, output;
            while (true) {
                input1.push_back(ele->getLhs());
                input2.push_back(ele->getRhs());
                output.push_back(ele);
                i++;
                if (i == procedureH->getBlock().size()) {
                    i--;
                    break;
                }
                ele = procedureH->getBlock().at(i);
                std::string  aaa = ele->getNodeName().substr(0, outputName.size());

                if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                    continue;
                else {
                    i--;
                    break;
                }
            }
             AddGenModel(input1, input2, output);
        }
        else assert(false);

        if (!functionCallFlag) {
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX) {
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                for (const auto &pair: this->tanNameMxIndex) {
                    if (finderName == pair.first)
                        this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            } else {
                for (const auto& pair : this->tanNameMxIndex) {
                    if (ele->getLhs() != nullptr)
                        if (ele->getLhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                    if (ele->getRhs() != nullptr)
                        if (ele->getRhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
        } else
            functionCallFlag = false;

        if (this->sboxFindFlag) {
            this->sboxFindFlag = false;
            for (const auto& name : this->tanNameMxIndex) {
                if (name.first == ele->getNodeName()) {
                    this->sboxIndexSave.push_back(name.second);
                    currRoundSboxIndex.push_back(name.second);
                }
            }
        }
    }

    for (const auto& rtn : procedureH->getReturns()) {
        for (const auto& pair : this->tanNameMxIndex) {
            if (rtn->getNodeName() == pair.first) {
                this->rtnMxIndex[pair.first] = pair.second;
                this->rtnIdxSave.push_back(pair.second);
            }
        }
    }

    std::vector<int> outputC;
    for (int & i : this->rtnIdxSave) {
        outputC.push_back(i);
    }
    this->differentialCharacteristic.push_back(outputC);

    this->roundSboxIndexSave.push_back(currRoundSboxIndex);
}

void DiffSWSAT::XORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right, const ThreeAddressNodePtr &result) {
    int inputIdx1 = 0, inputIdx2 = 0;
    for (const auto& pair : tanNameMxIndex) {
        if (pair.first == left->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == right->getNodeName())
            inputIdx2 = pair.second;
    }
    std::vector<int> inputIdx = {inputIdx1, inputIdx2};
    for (auto item : inputIdx) {
        if (item == 0) {
            if (!this->rtnIdxSave.empty()) {
                item = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = item;
            } else {
                item = this->ACounter;
                this->tanNameMxIndex[left->getNodeName()] = item;
                this->ACounter++;
            }
        }
    }
    int outputIdx = ACounter;
    tanNameMxIndex[result->getNodeName()] = outputIdx;
    ACounter++;
    DiffSATcons::wXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
}

void DiffSWSAT::linearPermuteGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
                                       const vector<ThreeAddressNodePtr> &output) {
    std::vector<int> inputIdx;
    std::vector<ThreeAddressNodePtr> inputTAN;
    if (input->getOp() == ASTNode::BOXINDEX) {
        ThreeAddressNodePtr left = input;
        while (left->getOp() == ASTNode::BOXINDEX) {
            inputTAN.push_back(left->getLhs());
            left = left->getRhs();
        }
        inputTAN.push_back(left);
    } else
        assert(false);

    for (auto & i : inputTAN) {
        bool iFlag = false;
        for (const auto& pair : tanNameMxIndex) {
            if (pair.first == i->getNodeName()) {
                inputIdx.push_back(pair.second);
                iFlag = true;
            }
        }
        if (!iFlag) {
            inputIdx.push_back(ACounter);
            tanNameMxIndex[i->getNodeName()] = ACounter;
            ACounter++;
        }
    }

    std::vector<int> outputIdx;

    for (const auto& i : output) {
        outputIdx.push_back(ACounter);
        tanNameMxIndex[i->getNodeName()] = ACounter;
        ACounter++;
    }
    if (this->cipherName == "MIBS_word_wise")
        this->branchNumMin[pbox->getNodeName()] = 5;

    //DiffSATcons::wLinear(this->modelPath, inputIdx, outputIdx,branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()],ACounter ,clauseCounter);
    DiffSATcons::wLinear_2(this->modelPath, inputIdx, outputIdx,branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()],ACounter ,clauseCounter);



}
void DiffSWSAT::ANDandORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
                                  const ThreeAddressNodePtr &result) {
    int inputIdx1 = 0, inputIdx2 = 0;
    for (const auto& pair : tanNameMxIndex) {
        if (pair.first == left->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == right->getNodeName())
            inputIdx2 = pair.second;
    }
    std::vector<int> inputIdx = {inputIdx1, inputIdx2};
    for (auto item : inputIdx) {
        if (item == 0) {
            if (!this->rtnIdxSave.empty()) {
                item = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = item;
            } else {
                item = this->ACounter;
                this->tanNameMxIndex[left->getNodeName()] = item;
                this->ACounter++;
            }
        }
    }
    int outputIdx = ACounter;
    tanNameMxIndex[result->getNodeName()] = outputIdx;
    ACounter++;
    DiffSATcons::wAndOr(this->modelPath, inputIdx1, inputIdx2, outputIdx,clauseCounter);
}
void DiffSWSAT::PboxGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
                              const ThreeAddressNodePtr &output) {
    std::vector<int> pboxValue = this->Box[pbox->getNodeName()];
    std::vector<int> inputIdx = extIdxFromTOUINTorBOXINDEX(input);
    std::vector<int> outputIdx;
    for (int i = 0; i < pboxValue.size(); ++i)
        outputIdx.push_back(0);
    for (int i = 0; i < pboxValue.size(); ++i)
        outputIdx[i] = inputIdx[pboxValue[i]];
    for (int i = 0; i < outputIdx.size(); ++i)
        this->tanNameMxIndex[output->getNodeName() + "_$B$_" + std::to_string(i)] = outputIdx[i];
}
void DiffSWSAT::AddGenModel(vector<ThreeAddressNodePtr> &input1, vector<ThreeAddressNodePtr> &input2,
                             const vector<ThreeAddressNodePtr> &output) {
    std::vector<int> inputIdx1, inputIdx2;
    for (auto in : input1) {
        if (tanNameMxIndex.count(in->getNodeName()) != 0) {
            inputIdx1.push_back(tanNameMxIndex.find(in->getNodeName())->second);
        } else if (!rtnIdxSave.empty()) {
            tanNameMxIndex[in->getNodeName()] = rtnIdxSave.front();
            inputIdx1.push_back(rtnIdxSave.front());
            rtnIdxSave.erase(rtnIdxSave.cbegin());
        } else {
            tanNameMxIndex[in->getNodeName()] = ACounter;
            inputIdx1.push_back(ACounter);
            ACounter++;
        }
    }
    for (auto in : input2) {
        if (tanNameMxIndex.count(in->getNodeName()) != 0) {
            inputIdx2.push_back(tanNameMxIndex.find(in->getNodeName())->second);
        } else if (!rtnIdxSave.empty()) {
            tanNameMxIndex[in->getNodeName()] = rtnIdxSave.front();
            inputIdx2.push_back(rtnIdxSave.front());
            rtnIdxSave.erase(rtnIdxSave.cbegin());
        } else {
            tanNameMxIndex[in->getNodeName()] = ACounter;
            inputIdx2.push_back(ACounter);
            ACounter++;
        }
    }

    std::vector<int> outputIdx;
    for (const auto& ele : output) {
        tanNameMxIndex[ele->getNodeName()] = ACounter;
        outputIdx.push_back(ACounter);
        ACounter++;
    }

    for (int i = 0; i < inputIdx1.size(); ++i) {
        switch (xorConSel) {
            case 1:
                DiffSATcons::wXor(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], clauseCounter);
                break;
            case 2:
                DiffSATcons::wXor(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i],clauseCounter);
                break;
            default:
                DiffSATcons::wXor(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], clauseCounter);
        }
    }
}

bool DiffSWSAT::isConstant(ThreeAddressNodePtr threeAddressNodePtr) {
    ThreeAddressNodePtr left = threeAddressNodePtr->getLhs();
    ThreeAddressNodePtr right = threeAddressNodePtr->getRhs();

    if (threeAddressNodePtr->getNodeType() == UINT)
        return true;
    else if (threeAddressNodePtr->getNodeName() == this->roundID)
        return true;
    else if (left == nullptr and right == nullptr)
        return false;
    else if (left != nullptr and right != nullptr) {
        if (left->getNodeType() == UINT and right->getNodeType() == UINT)
            return true;
        else if (left->getNodeType() == UINT and right->getNodeName() == roundID)
            return true;
        else if (right->getNodeType() == UINT and left->getNodeName() == roundID)
            return true;
        else
            return false;
    } else if (left != nullptr and right == nullptr) {
        if (left->getNodeType() == UINT)
            return true;
        if (left->getNodeName() == this->roundID)
            return true;
        else if (isConstant(left))
            return true;
        else
            return false;
    } else if (left == nullptr and right != nullptr) {
        if (right->getNodeType() == UINT)
            return true;
        if (right->getNodeName() == this->roundID)
            return true;
        else if (isConstant(right))
            return true;
        else
            return false;
    } else
        assert(false);
}




