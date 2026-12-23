//
// Created by ROG on 2024/11/25.
//

#ifndef DIFFSBSAT_H
#define DIFFSBSAT_H

#include "ProcedureH.h"
#include <utility>
#include <cmath>
#include <util/utilities.h>
#include "Transformer.h"
#include "Interpreter.h"
#include "Reduction.h"
#include "SyntaxGuided.h"
#include "BranchNum.h"
#include "DiffMILPcons.h"
#include "SboxModel.h"
#include "cadical.hpp"
#include "pb2cnf.h"
#include <numeric>

class DiffSBSAT {

private:
    std::string cipherName;
    vector<ProcedureHPtr> procedureHs;

    std::string target;
    std::string mode;
    int redMode;
    int gurobiTimer = 3600 * 24;
    int gurobiThreads = 8;
    int startRound = 1;
    int endRound = 5;
    int currentRound;

    int xorConSel = 2;
    int sboxConSel = 1;
    int matrixConSel = 2;


    bool speedup1 = false;
    bool speedup2 = false;

    bool ILPFlag = false; // ILP or MILP ?

    double timeTime;

    vector<vector<double>> satTime;
    vector<double> roundSatTime;

    vector<vector<double>> unsatTime;
    vector<double> roundUnsatTime;


    vector<int> finalResults;
    vector<double> finalClockTime;
    vector<double> finalTimeTime;

    std::string pathPrefix = std::string(DPATH) + "differential/BitWiseSAT/";
    std::string pathSuffix;
    std::string modelPath;
    std::string resultsPath;
    std::string diffCharacteristicPath;
    std::string finalResultsPath;

    std::map<std::string, std::vector<int>> Box;
    std::map<std::string, std::vector<std::vector<int>>> sboxIneqs;

    std::map<std::string, std::vector<std::vector<int>>> sboxCnf;

    std::vector<int> AtoSbox;
    //权重数组
    std::vector<int> dp_weight;

    // ---------------- split-count (ported from NewEasyBClin) ----------------
    // dp_weight_value[i] is the integer weight of dp_weight[i] in units of 1/weightScale.
    // Integer probability bits have weight == weightScale, fractional flags < weightScale.
    std::vector<int> dp_weight_value;
    int splitPrecision = 3;
    int weightScale = 1;
    bool splitApproximate = false;
    std::map<std::string, std::vector<int>> sboxBitWeights; // already multiplied to weightScale
    std::map<std::string, int> sboxWeightNum;
    bool isSplitCount() const { return this->solverch == "split" && this->mode == "DC"; }

    std::string method;

    int sboxRoundNum = 0;
    int as_low,as_high;

    std::string solverch;
    int sbox_weight_num;

    int clauseCounter = 0;
    int InitialLowerBound = 0;

    int activesbox = InitialLowerBound;
    int countProbability = InitialLowerBound;

    std::vector<vector<int>> auxiliary_var_u;

    std::vector<std::vector<int>> ARXineqs;

    std::vector<int> sboxExtWeighted;
    std::map<std::string, bool> sboxIfInjective;
    std::map<std::string, int> sboxInputSize;
    std::map<std::string, int> sboxOutputSize;
    std::map<std::string, int> branchNumMin;
    std::map<std::string, int> branchNumMax;

    int keySize = 160;
    int totalRoundNum = 80;
    float sboxMDP;
    int targetNdiffOrPr;
    int evaluationSize = 0;

    int blockSize;

    bool securityFlag = false;
    int securityRoundNumBound;

    int xCounter = 1;
    int dCounter = 1;
    int ACounter = 1;
    int PCounter = 1;
    int fCounter = 1;
    int yCounter = 1;

    int lastRoundACounter = 1, lastRoundPCounter = 1;
    std::vector<std::vector<int>> allRoundACounters, allRoundPCounters;

    map<std::string, int> tanNameMxIndex;
    map<std::string, int> rtnMxIndex;
    std::vector<int> rtnIdxSave;

    map<std::string, int> sboxNameMxIndex;
    std::vector<int> sboxRtnIdxSave;

    std::vector<std::vector<int>> differentialCharacteristic;

    std::vector<std::string> constantTan;

    int rndParamR;
    map<std::string, int> consTanNameMxVal;

    std::vector<vector<int>> eq_pboxm;

public:
    DiffSBSAT(std::vector<ProcedureHPtr> procedureHs, std::string target, std::string mode, int redMode);

    void setGurobiTimer(int timer) {this->gurobiTimer = timer;}
    void setGurobiThreads(int threads) {this->gurobiThreads = threads;}
    void setStartRound(int round) {this->startRound = round;}
    void setEndRound(int round) {this->endRound = round;}
    void setXorConSel(int select) {this->xorConSel = select;}
    void setSboxConSel(int select) {this->sboxConSel = select;}
    void setMatrixConSel(int select) {this->matrixConSel = select;}
    void setSpeedUp1() {this->speedup1 = true;}
    void setSpeedUp2() {this->speedup2 = true;}
    void setILP() {this->ILPFlag = true;}
    void setTotalRoundNum(int num) {this->totalRoundNum = num;}
    void setEvaluationSize(int evaluationSize) {this->evaluationSize = evaluationSize;}

    void setSolverch(std::string solverch) {this->solverch = solverch;}
    void setSplitPrecision(int precision) {this->splitPrecision = precision;}

    void setMethod(std::string method) {this->method = method;}
    void MGR();

    void cryptanalysis();

    void evaluation();

    void solver();

    void solver_para();

    void solver_incre();

    void solver_incre_bs();

    void solver_maxsat();

    void solver_unsat();

    void solver_BS();

    // split-count search: minimise the integer-bit count, then enumerate
    // (integer, fraction-class) count profiles in increasing total weight.
    void solver_split(bool evaluationMode);

    void resetModelState();

    std::string splitWeightText(long long value) const;

    void programGenModel();

    void roundFunctionGenModel(const ProcedureHPtr& procedureH);

    void sboxFunctionGenModel(const ProcedureHPtr& procedureH, std::vector<ThreeAddressNodePtr> input, std::vector<ThreeAddressNodePtr> output);

    void XORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result, bool ifSboxFuncCall);

    void ANDandORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result, bool ifSboxFuncCall);

    void SboxGenModel(const ThreeAddressNodePtr& sbox, const ThreeAddressNodePtr& input, const ThreeAddressNodePtr& output);

    void PboxGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input, const ThreeAddressNodePtr& output);

    void MatrixVectorGenModel(const ThreeAddressNodePtr& pboxm, const ThreeAddressNodePtr& input, const std::vector<ThreeAddressNodePtr>& output);
    void multiXORGenModel12(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result);
    void multiXORGenModel3(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result);

    void ADDandMINUSGenModel(std::vector<ThreeAddressNodePtr>& input1, std::vector<ThreeAddressNodePtr>& input2,
                             const std::vector<ThreeAddressNodePtr>& output, int AddOrMinus, bool ifSboxFuncCall);


    void preprocess(std::map<std::string, std::vector<int>> pboxM, std::map<std::string, std::vector<int>> Ffm) {
        std::map<std::string, int> sboxScales;
        auto iterator = this->Box.begin();
        while (iterator != this->Box.end()) {
            if (iterator->first.substr(0, 4) == "sbox") {

                std::string sboxName = iterator->first;
                //if (this->cipherName != "SKINNY_128_bitwise") {
                    SboxM sboxM(sboxName, iterator->second, this->mode, this->method,
                                isSplitCount() ? this->splitPrecision : -1);
                    this->sboxExtWeighted = sboxM.get_extWeighted();
                    this->sboxMDP = sboxM.getSboxMDP();
                    //std::vector<std::vector<int>> ineq_set = Red::reduction(this->redMode, sboxM);
                    //this->sboxIneqs[sboxName] = ineq_set;

                    this->sbox_weight_num = sboxM.get_weightnum_cnf();
                    if (isSplitCount()) {
                        this->sboxWeightNum[sboxName] = sboxM.get_weightnum_cnf();
                        this->sboxBitWeights[sboxName] = sboxM.get_cnf_weights();
                        sboxScales[sboxName] = sboxM.get_cnf_weight_scale();
                        this->splitApproximate |= sboxM.get_cnf_approximate();
                    }
                    if (this->redMode == 8) this->sboxCnf[sboxName] = Red::reduction(this->redMode, sboxM);
                    else this->sboxCnf[sboxName] = sboxM.get_sboxCnf();
                //}
                this->sboxIfInjective[sboxName] = sboxInjectiveCheck(iterator->second);
                sboxSizeGet(sboxName, iterator->second);
            }
            this->branchNumMin[iterator->first] = Red::branch_num_of_sbox(iterator->second);
            iterator++;
        }

        if (isSplitCount()) {
            // Common scale of all S-boxes; AND/OR and modular-addition bits cost one unit (= weightScale).
            this->weightScale = 1;
            for (const auto &entry : sboxScales)
                this->weightScale = std::lcm(this->weightScale, entry.second);
            for (auto &entry : this->sboxBitWeights)
                for (int &w : entry.second)
                    w *= this->weightScale / sboxScales[entry.first];
            std::cout << "[split-count] common weight_scale " << this->weightScale << std::endl;
        }

        SboxM sboxM(this->cipherName, this->mode);
        this->ARXineqs = Red::reduction(1, sboxM);

        auto iterM = pboxM.begin();
        while (iterM != pboxM.end()) {
            BranchN branchN(iterM->second, Ffm[iterM->first], "b");
            std::vector<int> branches = branchN.getBranchNum();
            this->branchNumMin[iterM->first] = branches[0];
            this->branchNumMax[iterM->first] = branches[1];
            iterM++;
        }

        this->pathSuffix = this->cipherName + "/" + this->mode + "/xor" + std::to_string(this->xorConSel) +
                           "_sbox" + std::to_string(this->sboxConSel) + "_matrix" + std::to_string(this->matrixConSel);
        switch (this->redMode) {
            case 1:
                this->pathSuffix += "_greedy_sun";
                break;
            case 2:
                this->pathSuffix += "_sub_milp";
                break;
            case 3:
                this->pathSuffix += "_convex_hull_tech";
                break;
            case 4:
                this->pathSuffix += "_logic_cond";
                break;
            case 5:
                this->pathSuffix += "_comb233";
                break;
            case 6:
                this->pathSuffix += "_superball";
                break;
            case 7:
                this->pathSuffix += "_cnf";
                break;
            default:
                this->pathSuffix += "_greedy_sun";
                break;
        }

        if (speedup1) this->pathSuffix += "_speedup1";
        if (speedup2) this->pathSuffix += "_speedup2";

        if (this->solverch == "maxsat") {
            this->pathSuffix += "_maxsat";
        } else if (this->solverch == "unsat") {
            this->pathSuffix += "_unsat";
        }else if (this->solverch == "bs") {
            this->pathSuffix += "_bs";
        }else if (this->solverch == "incre") {
            this->pathSuffix += "_incre";
        }else if (this->solverch == "incre_bs") {
            this->pathSuffix += "_incre_bs";
        }else if (this->solverch == "split") {
            this->pathSuffix += "_split_p" + std::to_string(this->splitPrecision);
        }
        this->pathSuffix += "/";
    }

    static bool sboxInjectiveCheck(std::vector<int> sbox) {
        set<int> arr;
        pair<set<int>::iterator,bool> pr;
        for(auto it=sbox.begin();it<sbox.end();it++){
            pr = arr.insert(*it);
            if(!pr.second){
                return false;
            }
        }
        return true;
    }

    void sboxSizeGet(std::string name, std::vector<int> sbox) {
        sboxInputSize[name] = int(log2(sbox.size()));
        map<int, int> sboxMap;
        for (int & i : sbox) {
            sboxMap[i]++;
        }
        sboxOutputSize[name] = int(log2(sboxMap.size()));
    }

    bool isConstant(ThreeAddressNodePtr threeAddressNodePtr) {
        ThreeAddressNodePtr left = threeAddressNodePtr->getLhs();
        ThreeAddressNodePtr right = threeAddressNodePtr->getRhs();

        if (left and std::find(this->constantTan.begin(), this->constantTan.end(), left->getNodeName()) != this->constantTan.end()) {
            constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }
        if (right and std::find(this->constantTan.begin(), this->constantTan.end(), right->getNodeName()) != this->constantTan.end()) {
            constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }

        if (threeAddressNodePtr->getNodeName().find("_symbol_", 0) != std::string::npos) {
            this->constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }

        int counter = 0;
        for (auto c : threeAddressNodePtr->getNodeName()) {
            if (48 <= c and c <= 57) {
                counter++;
            }
        }
        if (counter == threeAddressNodePtr->getNodeName().size()) {
            this->constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }

        if (left) {
            if ((threeAddressNodePtr->getOp() == ASTNode::SYMBOLINDEX and left->getNodeType() == NodeType::PARAMETER)) {
                this->constantTan.push_back(threeAddressNodePtr->getNodeName());
                return true;
            }
        }

        return false;
    }

    std::vector<int> extIdxFromTOUINTorBOXINDEX(const ThreeAddressNodePtr& input) {
        std::vector<int> extIdx;
        if (input->getOp() == ASTNode::TOUINT) {
            ThreeAddressNodePtr left = input->getLhs();
            int x = 1;
            x++;
            x--;
            while (left->getOp() == ASTNode::BOXINDEX) {
                if (tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                    extIdx.push_back(tanNameMxIndex.find(left->getLhs()->getNodeName())->second);
                    left = left->getRhs();
                }
                else if (!rtnIdxSave.empty()) {
                    tanNameMxIndex[left->getLhs()->getNodeName()] = rtnIdxSave.front();
                    extIdx.push_back(rtnIdxSave.front());
                    rtnIdxSave.erase(rtnIdxSave.cbegin());
                    left = left->getRhs();
                } else {
                    tanNameMxIndex[left->getLhs()->getNodeName()] = xCounter;
                    extIdx.push_back(xCounter);
                    xCounter++;
                    left = left->getRhs();
                }
            }
            if (!rtnIdxSave.empty()) {
                tanNameMxIndex[left->getLhs()->getNodeName()] = rtnIdxSave.front();
                extIdx.push_back(rtnIdxSave.front());
                rtnIdxSave.erase(rtnIdxSave.cbegin());
            } else if (tanNameMxIndex.count(left->getNodeName()) != 0) {
                extIdx.push_back(tanNameMxIndex.find(left->getNodeName())->second);
            } else {
                tanNameMxIndex[left->getLhs()->getNodeName()] = xCounter;
                extIdx.push_back(xCounter);
                xCounter++;
            }
        } else if (input->getOp() == ASTNode::BOXINDEX) {
            ThreeAddressNodePtr left = input;
            while (left->getOp() == ASTNode::BOXINDEX) {
                if (tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                    extIdx.push_back(tanNameMxIndex.find(left->getLhs()->getNodeName())->second);
                    left = left->getRhs();
                }
                else if (left->getLhs() != nullptr and left->getRhs() != nullptr) {
                    if (left->getLhs()->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getLhs()->getNodeType() != UINT1) {
                        if (tanNameMxIndex.count(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                 left->getLhs()->getRhs()->getNodeName()) != 0) {
                            extIdx.push_back(tanNameMxIndex.find(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                                 left->getLhs()->getRhs()->getNodeName())->second);
                            tanNameMxIndex[left->getNodeName()] = tanNameMxIndex.find(left->getLhs()->getLhs()->getNodeName() + "_$B$_" +
                                                                                      left->getLhs()->getRhs()->getNodeName())->second;
                            left = left->getRhs();
                        } else
                            assert(false);
                    }
                }
                else if (!rtnIdxSave.empty()) {
                    tanNameMxIndex[left->getLhs()->getNodeName()] = rtnIdxSave.front();
                    extIdx.push_back(rtnIdxSave.front());
                    rtnIdxSave.erase(rtnIdxSave.cbegin());
                    left = left->getRhs();
                } else {
                    tanNameMxIndex[left->getLhs()->getNodeName()] = xCounter;
                    extIdx.push_back(xCounter);
                    xCounter++;
                    left = left->getRhs();
                }
            }
            if (!rtnIdxSave.empty()) {
                tanNameMxIndex[left->getNodeName()] = rtnIdxSave.front();
                extIdx.push_back(rtnIdxSave.front());
                rtnIdxSave.erase(rtnIdxSave.cbegin());
            } else if (tanNameMxIndex.count(left->getNodeName()) != 0) {
                extIdx.push_back(tanNameMxIndex.find(left->getNodeName())->second);
            } else {
                tanNameMxIndex[left->getNodeName()] = xCounter;
                extIdx.push_back(xCounter);
                xCounter++;
            }
        } else assert(false);
        return extIdx;
    }

    static std::vector<int> shiftVec(std::vector<int> input, int shiftNum) {
        std::vector<int> rtn;
        for (int i = shiftNum; i < input.size(); ++i) {
            rtn.push_back(input[i]);
        }
        for (int i = rtn.size(); i < input.size(); ++i) {
            rtn.push_back(0);
        }
        return rtn;
    }

    static int transNodeTypeSize(NodeType nodeType) {
        if (nodeType == UINT) {
            return 0;
        }
        else if (nodeType == UINT1) {
            return 1;
        }
        else if (nodeType == UINT4) {
            return 4;
        }
        else if (nodeType == UINT6) {
            return 6;
        }
        else if (nodeType == UINT8) {
            return 8;
        }
        else if (nodeType == UINT12) {
            return 12;
        }
        else if (nodeType == UINT16) {
            return 16;
        }
        else if (nodeType == UINT32) {
            return 32;
        }
        else if (nodeType == UINT64) {
            return 64;
        }
        else if (nodeType == UINT128) {
            return 128;
        }
        else if (nodeType == UINT256) {
            return 256;
        }
        return 0;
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

// matrix-vector product for primitive representation (PRMatrix for short)
    std::vector<std::vector<int>> PRMatrixGen(std::vector<std::vector<int>> matrixIn,
                                                      std::vector<std::vector<int>> Ffm, int uintsize) {

        std::vector<std::vector<int>> PRMatrix, PRMatrixInverse;
        for (int i = 0; i < matrixIn.size() * uintsize; ++i) {
            std::vector<int> initT;
            for (int j = 0; j < matrixIn.size() * uintsize; ++j) {
                initT.push_back(0);
            }
            PRMatrix.push_back(initT);
        }

        for (int i = 0; i < matrixIn.size(); ++i) {
            for (int j = 0; j < uintsize; ++j) {
                std::vector<int> vectorIn, vectorOut;
                // init vectorIn
                for (int k = 0; k < matrixIn.size(); ++k) {
                    vectorIn.push_back(0);
                }
                // 根据j来确定VectorIn的非0元素的值
                vectorIn[i] = pow(2, uintsize - 1 - j);

                // 因为所有的矩阵都是方阵，所以可以统一按照input size来访问所有的矩阵元素
                for (int k = 0; k < vectorIn.size(); ++k) {
                    int t = 0;
                    for (int l = 0; l < vectorIn.size(); ++l) {
                        t ^= Ffm[matrixIn[k][l]][vectorIn[l]];
                    }
                    vectorOut.push_back(t);
                }

                // 现在我们得到了最终PRMatrix的每一列，即vectorOut，我们要将其转换为uint1，然后保存每一列
                std::vector<int> PRVectorOut;
                for (int k = 0; k < vectorOut.size(); ++k) {
                    std::string eleStr = std::to_string(utilities::d_to_b(vectorOut[k]));
                    std::string pre = "";
                    for (int l = 0; l < uintsize - eleStr.size(); ++l) {
                        pre += "0";
                    }
                    eleStr = pre + eleStr;
                    for (int l = 0; l < eleStr.size(); ++l) {
                        PRVectorOut.push_back(stoi(eleStr.substr(l,1)));
                    }
                }
                PRMatrixInverse.push_back(PRVectorOut);
            }
        }

        for (int i = 0; i < PRMatrixInverse.size(); ++i) {
            for (int j = 0; j < PRMatrixInverse[i].size(); ++j) {
                PRMatrix[i][j] = PRMatrixInverse[j][i];
            }
        }
        return PRMatrix;
    }


    //glucose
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






#endif //DIFFSBSAT_H
