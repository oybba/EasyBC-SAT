//
// Created by Septi on 6/6/2023.
//

#ifndef EASYBC_TruncDiffBPTSWMILP_H
#define EASYBC_TruncDiffBPTSWMILP_H

#include "ProcedureH.h"
#include <utility>
#include <utilities.h>

#include "BranchingPropertyTableCalculator.h"
#include "Transformer.h"
#include "SboxModel.h"
#include "gurobi_c++.h"
#include "Reduction.h"
#include "BPTReduction.h"
#include "BranchNum.h"
#include "TruncDiffBPTMILPcons.h"


class TruncDiffBPTSWMILP {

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

    std::string pathPrefix = std::string(DPATH) + "trunBPTdifferential/WordWiseMILP/";
    std::string pathSuffix;
    std::string modelPath;
    std::string resultsPath;
    std::string diffCharacteristicPath;
    std::string finalResultsPath;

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

    bool securityFlag = false;
    int securityRoundNumBound;

    int dCounter = 1;
    int ACounter = 1;
    //概率计数
    int PCounter = 1;
    //计数xor的概率
    int xorPCounter = 1;
    //reduction方法
    int redMode;

    std::map<std::string, int> tanNameMxIndex;
    std::map<std::string, int> rtnMxIndex;
    std::vector<int> rtnIdxSave;
    bool sboxFindFlag = false;
    std::vector<int> sboxIndexSave;
    std::vector<std::vector<int>> roundSboxIndexSave;

    std::string roundID;

    std::vector<std::vector<int>> differentialCharacteristic;

    //存每轮的Pcounter
    std::vector<std::vector<int>> roundPcounterIndexSave;

    //存每轮的pboxM对应的index
    std::vector<std::vector<int>> roundPboxMIndexSave;

    //BPT得到的不等式
    std::map<std::string, std::vector<std::vector<int>>> BPTIneqs;
    //BPT对应的Pcounter的权重和个数
    std::vector<int> BPTExtWeighted;

public:

    TruncDiffBPTSWMILP(const vector<ProcedureHPtr>& procedureHs, std::string target,int redMode);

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

    void MGR();

    void cryptanalysis();

    void evaluation();

    void solver();

    void programGenModel();

    void roundFunctionGenModel(const ProcedureHPtr& procedureH,const int roundCounter);

    void XORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result);

    void ANDandORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right, const ThreeAddressNodePtr& result);

    void PboxGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input, const ThreeAddressNodePtr& output);

    //添加一个记录当前轮数的参数
    void linearPermuteGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input, const std::vector<ThreeAddressNodePtr>& output,const int curRoundNumber);

    void AddGenModel(std::vector<ThreeAddressNodePtr>& input1, std::vector<ThreeAddressNodePtr>& input2, const std::vector<ThreeAddressNodePtr>& output);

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
        //处理MC矩阵 iterM是pboxM计数器，处理每个pboxM，不对，这里应该已经实现了啊？但是命名可能不对？试一下
        auto iterM = pboxM.begin();
        while (iterM != pboxM.end()) {
            //这里计算的是分支数 看一下这里的ff咋存的
            // BranchN branchN(iterM->second, Ffm[iterM->first], "w");
            // std::vector<int> branches = branchN.getBranchNum();
            // this->branchNumMin[iterM->first] = branches[0];
            // this->branchNumMax[iterM->first] = branches[1];

            //TODO：实现BPT吧在这里 问题是BPT使用的ffm应该是bitwise的，所以这里的实现看看就好，不太对啊
            //或者说我实现一个密码，用wordwise，但是给出bitwise的ffm？/或者直接对bitwise
            //这里的问题是 pboxM和ffm都是一维矩阵,所以需要转成二维矩阵
            //那我的实现要改一下,最后也不需要path吧,直接存就好
            BPTCalculator bpt(iterM->first, iterM->second,  Ffm[iterM->first]);
            //计算bpt表格 true表示计算整数;false表示计算小数[3位],可以从文件中读取生成的BPT
            bpt.calculateBranchingTable(true);
            bpt.sage_inGen();//看看结果
            bpt.sage_ext();//记得调用
            //也可以在这里实现缩减不等式

            //todo但是我在实现bpt的这个方法里没考虑过2个及以上的MC，后续还要改进
            //当前bpt的不等式；
            // this->BPTIneqs[iterM->first] = bpt.sage_ineqs();
            this->BPTExtWeighted = bpt.ext_weighted();

            // 根据给定的缩减模式，对 BPT进行约简
            // std::vector<std::vector<int>> ineq_set = BPTRed::reduction(this->redMode, bpt);
            //  this->BPTIneqs[iterM->first] = ineq_set;

            //那这里的sage只有一个吗》
            this->BPTIneqs[iterM->first]= BPTRed::reduction(this->redMode, bpt);
            //要构建约束一会再说
            iterM++;
        }

        this->pathSuffix = this->cipherName + "/xor" + std::to_string(this->xorConSel);
        //增加red模式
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
        // case 6:
        //     this->pathSuffix += "_superball";
        //     break;
        // case 7:
        //     this->pathSuffix += "_cnf";
            break;
        default:
            this->pathSuffix += "_greedy_sun";
            break;
        }

        if (this->speedup1) this->pathSuffix += "_speedup1";
        if (this->speedup2) this->pathSuffix += "_speedup2";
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

};

#endif //EASYBC_TruncDiffBPTSWMILP_H
