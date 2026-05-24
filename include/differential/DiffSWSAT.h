//
// Created by ROG on 2024/9/25.
//

#ifndef DIFFSWSAT_H
#define DIFFSWSAT_H
#include "ProcedureH.h"
#include <utility>
#include <utilities.h>
#include "Transformer.h"
#include "SboxModel.h"
#include "gurobi_c++.h"
#include "Reduction.h"
#include "BranchNum.h"
#include "DiffMILPcons.h"
#include "cadical.hpp"
class DiffSWSAT {

private:
    std::string cipherName;
    std::vector<ProcedureHPtr> procedureHs;

    std::string target;
    int gurobiTimer = 3600 * 12;
    int gurobiThreads = 8;
    int startRound = 1;
    int endRound = 5;
    int currentRound;

    int xorConSel = 1; // 1-2
    int linearConSel = 1; // 1-2

    bool speedup1 = false;
    bool speedup2 = false;

    bool ILPFlag = false; // ILP or MILP ?

    vector<int> finalResults;
    vector<double> finalClockTime;
    vector<double> finalTimeTime;

    std::vector<int> Matrix;


    double timeTime;

    vector<vector<double>> satTime;
    vector<double> roundSatTime;

    vector<vector<double>> unsatTime;
    vector<double> roundUnsatTime;

    std::string pathPrefix = std::string(DPATH) + "differential/WordWiseSAT/";
    std::string pathSuffix;
    std::string modelPath;
    std::string resultsPath;
    std::string diffCharacteristicPath;
    std::string finalResultsPath;
    std::string solverch;

    std::map<std::string, std::vector<int>> Box;
    std::map<std::string, int> branchNumMin;
    std::map<std::string, int> branchNumMax;

    int keySize;
    int totalRoundNum;
    float sboxMDP;
    int targetNdiff;
    int blockSize;
    int wordSize;
    int evaluationSize = 0;

    int sboxRoundNum = 0;
    int as_low,as_high;

    bool securityFlag = false;
    int securityRoundNumBound;

    int dCounter = 1;
    int ACounter = 1;

    int clauseCounter = 0;
    int InitialLowerBound = 0;
    int activesbox = InitialLowerBound;
    std::vector<vector<int>> auxiliary_var_u;

    std::map<std::string, int> tanNameMxIndex;
    std::map<std::string, int> rtnMxIndex;
    std::vector<int> rtnIdxSave;
    bool sboxFindFlag = false;
    std::vector<int> sboxIndexSave;
    std::vector<std::vector<int>> roundSboxIndexSave;

    std::string roundID;

    std::vector<std::vector<int>> differentialCharacteristic;

public:
    DiffSWSAT(const vector<ProcedureHPtr>& procedureHs, std::string target);
    void setGurobiTimer(int timer) {this->gurobiTimer = timer;}
    void setGurobiThreads(int threads) {this->gurobiThreads = threads;}
    void setStartRound(int round) {this->startRound = round;}
    void setEndRound(int round) {this->endRound = round;}
    void setXorConSel(int select) {this->xorConSel = select;}
    void setLinearConSel(int select) {this->linearConSel = select;}
    void setSpeedUp1() {this->speedup1 = true;}
    void setSpeedUp2() {this->speedup2 = true;}
    void setILP() {this->ILPFlag = true;}
    void setTotalRoundNum(int num) {this->totalRoundNum = num;}
    void setEvaluationSize(int evaluationSize) {this->evaluationSize = evaluationSize;}
    void setSolverch(std::string solverch) {this->solverch = solverch;}

    void MGR();

    void solver();

    void solver_incre();

    void solver_maxsat();

    void solver_unsat();

    void solver_BS();

    void cryptanalysis();

    // 顺序编码建模
    void GenSequentialEncoding();

    void programGenModel();

    void roundFunctionGenModel(const ProcedureHPtr& procedureH);

    void XORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result);

    void ANDandORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result);

    void linearPermuteGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input, const std::vector<ThreeAddressNodePtr>& output);

    void AddGenModel(std::vector<ThreeAddressNodePtr>& input1, std::vector<ThreeAddressNodePtr>& input2, const std::vector<ThreeAddressNodePtr>& output);

    void PboxGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input, const ThreeAddressNodePtr& output);

    void preprocess(std::map<std::string, std::vector<int>> pboxM, std::map<std::string, std::vector<int>> Ffm) {
        auto iterator = Box.begin();
        while (iterator != Box.end()) {
            if (iterator->first.substr(0, 4) == "sbox") {
                std::string sboxName = iterator->first;
                if (iterator->second.size() <= 32) {
                    SboxM sboxM(sboxName, iterator->second, "AS");
                    this->sboxMDP = sboxM.getSboxMDP();
                } else if (this->cipherName == "AES_128_128") {
                    this->sboxMDP = 6;
                }
            }
            this->branchNumMin[iterator->first] = Red::branch_num_of_sbox(iterator->second);
            iterator++;
        }
        auto iterM = pboxM.begin();
        while (iterM != pboxM.end()) {
            this->Matrix = iterM->second;
            BranchN branchN(iterM->second, Ffm[iterM->first], "w");
            std::vector<int> branches = branchN.getBranchNum();
            this->branchNumMin[iterM->first] = branches[0];
            this->branchNumMax[iterM->first] = branches[1];
            iterM++;
        }

        this->pathSuffix = this->cipherName + "/xor" + std::to_string(this->xorConSel) +
                           "_linear" + std::to_string(this->linearConSel);
        if (this->speedup1) this->pathSuffix += "_speedup1";
        if (this->speedup2) this->pathSuffix += "_speedup2";

        if (this->solverch == "maxsat") {
            this->pathSuffix += "_maxsat";
        } else if (this->solverch == "unsat") {
            this->pathSuffix += "_unsat";
        }else if (this->solverch == "bs") {
            this->pathSuffix += "_bs";
        }else if (this->solverch == "incre") {
            this->pathSuffix += "_incre";
        }
        this->pathSuffix += "/";
    }

    bool isConstant(ThreeAddressNodePtr threeAddressNodePtr);



    std::vector<int> extIdxFromTOUINTorBOXINDEX(const ThreeAddressNodePtr& input) {
        std::vector<int> extIdx;
        if (input->getOp() == ASTNode::TOUINT) {
            ThreeAddressNodePtr left = input->getLhs();
            while (left->getOp() == ASTNode::BOXINDEX) {
                if (this->tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                    extIdx.push_back(this->tanNameMxIndex.find(left->getLhs()->getNodeName())->second);
                    left = left->getRhs();
                }
                else if (!this->rtnIdxSave.empty()) {
                    this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->rtnIdxSave.front();
                    extIdx.push_back(this->rtnIdxSave.front());
                    this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                    left = left->getRhs();
                } else {
                    this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->ACounter;
                    extIdx.push_back(this->ACounter);
                    this->ACounter++;
                    left = left->getRhs();
                }
            }
            if (!this->rtnIdxSave.empty()) {
                this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->rtnIdxSave.front();
                extIdx.push_back(this->rtnIdxSave.front());
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            } else if (this->tanNameMxIndex.count(left->getNodeName()) != 0) {
                extIdx.push_back(this->tanNameMxIndex.find(left->getNodeName())->second);
            } else {
                this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->ACounter;
                extIdx.push_back(this->ACounter);
                this->ACounter++;
            }
        } else if (input->getOp() == ASTNode::BOXINDEX) {
            ThreeAddressNodePtr left = input;
            while (left->getOp() == ASTNode::BOXINDEX) {
                if (this->tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                    extIdx.push_back(this->tanNameMxIndex.find(left->getLhs()->getNodeName())->second);
                    left = left->getRhs();
                }
                else if (left->getLhs() != nullptr and left->getRhs() != nullptr) {
                    if (left->getLhs()->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getLhs()->getNodeType() != UINT1) {
                        if (this->tanNameMxIndex.count(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                 left->getLhs()->getRhs()->getNodeName()) != 0) {
                            extIdx.push_back(this->tanNameMxIndex.find(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                                 left->getLhs()->getRhs()->getNodeName())->second);
                            this->tanNameMxIndex[left->getNodeName()] = this->tanNameMxIndex.find(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                                                      left->getLhs()->getRhs()->getNodeName())->second;
                            left = left->getRhs();
                        } else
                            assert(false);
                    }
                }
                else if (!this->rtnIdxSave.empty()) {
                    this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->rtnIdxSave.front();
                    extIdx.push_back(this->rtnIdxSave.front());
                    this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                    left = left->getRhs();
                } else {
                    this->tanNameMxIndex[left->getLhs()->getNodeName()] = this->ACounter;
                    extIdx.push_back(this->ACounter);
                    this->ACounter++;
                    left = left->getRhs();
                }
            }
            if (!this->rtnIdxSave.empty()) {
                this->tanNameMxIndex[left->getNodeName()] = this->rtnIdxSave.front();
                extIdx.push_back(this->rtnIdxSave.front());
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            } else if (this->tanNameMxIndex.count(left->getNodeName()) != 0) {
                extIdx.push_back(this->tanNameMxIndex.find(left->getNodeName())->second);
            } else {
                this->tanNameMxIndex[left->getNodeName()] = this->ACounter;
                extIdx.push_back(this->ACounter);
                this->ACounter++;
            }
        } else assert(false);
        return extIdx;
    }

    // 读取CNF文件，返回子句列表（不包含结尾0）
    vector<vector<int>> read_cnf(const string& filename) {
        vector<vector<int>> clauses;
        ifstream file(filename);
        string line;
        while (getline(file, line)) {
            if (line.empty() || line[0] == 'c' || line[0] == 'p')
                continue;
            istringstream iss(line);
            vector<int> clause;
            int lit;
            while (iss >> lit && lit != 0)
                clause.push_back(lit);
            clauses.push_back(clause);
        }
        return clauses;
    }

    //新版本的unsat
    int countTrueVarsInSolution2(const std::string& filePath, const std::vector<int>& vars) {
        std::ifstream fin(filePath);
        if (!fin.is_open()) {
            throw std::runtime_error("Failed to open file: " + filePath);
        }

        // 方便快速判断某个变量是否在目标数组中
        std::unordered_set<int> targetVars(vars.begin(), vars.end());

        std::string line;
        while (std::getline(fin, line)) {
            if (line.empty()) {
                continue;
            }

            std::istringstream iss(line);
            std::string firstToken;
            iss >> firstToken;

            // 只处理以 v 开头的解行
            if (firstToken != "v") {
                continue;
            }

            int count = 0;
            int val;

            while (iss >> val) {
                if (val == 0) {
                    break;
                }

                // val > 0 表示该变量取值为 1
                if (val > 0 && targetVars.count(val)) {
                    ++count;
                }
            }

            return count;  // 找到第一行 v ... 后直接返回
        }

        throw std::runtime_error("No solution line starting with 'v' found in file.");
    }

    //mallob
    int countTrueVarsInSolution(const std::string& filePath, const std::vector<int>& vars) {
        std::ifstream fin(filePath);
        if (!fin.is_open()) {
            throw std::runtime_error("Failed to open file: " + filePath);
        }

        std::unordered_set<int> targetVars(vars.begin(), vars.end());

        std::string line;

        // 第一行：必须是 s SATISFIABLE
        if (!std::getline(fin, line)) {
            throw std::runtime_error("File is empty.");
        }
        if (line.find("s SATISFIABLE") == std::string::npos) {
            throw std::runtime_error("First line is not 's SATISFIABLE'.");
        }

        // 第二行：解数组
        if (!std::getline(fin, line)) {
            throw std::runtime_error("Missing solution array line.");
        }

        // 去掉 [ 和 ]
        for (char& ch : line) {
            if (ch == '[' || ch == ']' || ch == ',') {
                ch = ' ';
            }
        }

        std::istringstream iss(line);
        int val;
        int count = 0;

        while (iss >> val) {
            if (val > 0 && targetVars.count(val)) {
                ++count;
            }
        }

        return count;
    }

};
#endif //DIFFSWSAT_H
