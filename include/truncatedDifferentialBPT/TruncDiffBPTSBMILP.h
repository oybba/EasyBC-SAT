//
// Created by Septi on 5/22/2023.
//

#ifndef EASYBC_TruncDiffBPTSBMILP_H
#define EASYBC_TruncDiffBPTSBMILP_H

#include "ProcedureH.h"
#include <utility>
#include <cmath>
#include <util/utilities.h>
#include "Transformer.h"
#include "Interpreter.h"
#include "Reduction.h"
#include "SyntaxGuided.h"
#include "BranchNum.h"
#include "TruncDiffBPTMILPcons.h"
#include "SboxModel.h"
#include "BranchingPropertyTableCalculator.h"

// DiffSBMILP 类 按bit
class TruncDiffBPTSBMILP {

private:
    std::string cipherName;
    vector<ProcedureHPtr> procedureHs;//预处理过
//截断差分-文件夹
    std::string target;
    std::string mode;
    int redMode;
    int gurobiTimer = 3600 * 24;
    int gurobiThreads = 8;
    int startRound = 1;
    int endRound = 5;
    int currentRound;

    int xorConSel = 2;//
    int sboxConSel = 1;
    int matrixConSel = 2;


    bool speedup1 = false;//加速操作
    bool speedup2 = false;

    bool ILPFlag = false; // ILP 无小数


    vector<int> finalResults;
    vector<double> finalClockTime;
    vector<double> finalTimeTime;

    std::string pathPrefix = std::string(DPATH) + "trunBPTdifferential/bitWiseMILP/";
    std::string pathSuffix;
    std::string modelPath;
    std::string resultsPath;
    std::string diffCharacteristicPath;
    std::string finalResultsPath;

    std::map<std::string, std::vector<int>> Box;
    std::map<std::string, std::vector<std::vector<int>>> sboxIneqs;
    std::vector<std::vector<int>> ARXineqs;//模加

    std::vector<int> sboxExtWeighted;//不同位权值不同
    std::map<std::string, bool> sboxIfInjective;
    std::map<std::string, int> sboxInputSize;
    std::map<std::string, int> sboxOutputSize;
    std::map<std::string, int> branchNumMin;
    std::map<std::string, int> branchNumMax;

    int keySize = 160;
    int totalRoundNum = 80;
    float sboxMDP;// ？
    int targetNdiffOrPr;//evaluation的目标值
    int evaluationSize = 0;

    int blockSize;

    bool securityFlag = false;
    int securityRoundNumBound;
    //x 中间变量；dCounter：给差分特征向量中的元素编号；
    //ACounter：用于给 A 变量(活动 S-盒)编号。PCounter：用于给 P 变量(概率)编号。
    //fCounter：用于给 f 函数(差分特征函数)编号。yCounter:用于给 y 变量(密文比特)编号。
    int xCounter = 1;
    int dCounter = 1;
    int ACounter = 1;
    int PCounter = 1;
    int fCounter = 1;
    int yCounter = 1;

    int lastRoundACounter = 1, lastRoundPCounter = 1;
    std::vector<std::vector<int>> allRoundACounters, allRoundPCounters;

    // 三地址 操作符和id的map映射
    map<std::string, int> tanNameMxIndex;//变量名与counter映射关系 节点名称到索引的映射
    map<std::string, int> rtnMxIndex;//return 返回值节点到索引的映射
    std::vector<int> rtnIdxSave;  //保存返回值索引的列表
    //当 tanNameMxIndex 中找不到某个节点的索引时，会从 rtnIdxSave 中取出一个索引值并分配给该节点。使用后，该索引会从 rtnIdxSave 中移除。

    map<std::string, int> sboxNameMxIndex;
    std::vector<int> sboxRtnIdxSave;

    std::vector<std::vector<int>> differentialCharacteristic;

    std::vector<std::string> constantTan;

    int rndParamR;
    map<std::string, int> consTanNameMxVal;

public:
    TruncDiffBPTSBMILP(std::vector<ProcedureHPtr> procedureHs, std::string target, std::string mode, int redMode);

    void setGurobiTimer(int timer) { this->gurobiTimer = timer; }
    void setGurobiThreads(int threads) { this->gurobiThreads = threads; }
    void setStartRound(int round) { this->startRound = round; }
    void setEndRound(int round) { this->endRound = round; }
    void setXorConSel(int select) { this->xorConSel = select; }
    void setSboxConSel(int select) { this->sboxConSel = select;}
    void setMatrixConSel(int select) {this->matrixConSel = select;}
    void setSpeedUp1() {this->speedup1 = true;}
    void setSpeedUp2() {this->speedup2 = true;}
    void setILP() {this->ILPFlag = true;}
    void setTotalRoundNum(int num) {this->totalRoundNum = num;}
    void setEvaluationSize(int evaluationSize) {this->evaluationSize = evaluationSize;}


    void MGR();

    void cryptanalysis();
//安全就停止
    void evaluation();

    void solver();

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

//准备和配置各种参数和设置。处理 S 盒和 P 盒，计算分支数，并根据缩减模式和其他配置设置模型文件的路径
    //pboxm定义了通过矩阵-向量乘积进行线性变换的矩阵。
    //ffm描述了在分组密码中可能变化的有限域乘法（⊗）仅在使用pboxm执行线性变换时才需要
    void preprocess(std::map<std::string, std::vector<int>> pboxM, std::map<std::string, std::vector<int>> Ffm) {
        // iterator 变量用于遍历 DiffSBMILP 类中的 Box 映射。它迭代映射中的每个键值对，使代码能够对存储在 Box 映射中的每个 S 盒执行操作。
        auto iterator = this->Box.begin();
        while (iterator != this->Box.end()) {
            //通过前四位判断是否为sbox
            if (iterator->first.substr(0, 4) == "sbox") {
                std::string sboxName = iterator->first;
                if (this->cipherName != "SKINNY_128_bitwise") {
                // S盒建模初始化
                    SboxM sboxM(sboxName, iterator->second, this->mode);
                    this->sboxExtWeighted = sboxM.get_extWeighted();
                    this->sboxMDP = sboxM.getSboxMDP();
                    // 根据给定的缩减模式，对 S 盒进行约简
                    std::vector<std::vector<int>> ineq_set = Red::reduction(this->redMode, sboxM);
                    this->sboxIneqs[sboxName] = ineq_set;
                }
                //检查 S 盒是否为单射
                this->sboxIfInjective[sboxName] = sboxInjectiveCheck(iterator->second);
                // 获取 S 盒的输入和输出大小
                sboxSizeGet(sboxName, iterator->second);
            }
            //计算每个 S 盒的最小分支数。
            this->branchNumMin[iterator->first] = Red::branch_num_of_sbox(iterator->second);
            iterator++;
        }
        //s盒初始化
        SboxM sboxM(this->cipherName, this->mode);
        //得到不等式
        this->ARXineqs = Red::reduction(1, sboxM);
        //求pbox的最大最小分支数
        auto iterM = pboxM.begin();
        while (iterM != pboxM.end()) {
            //TODO：实现BPT吧在这里
            //这里的问题是 pboxM和ffm都是一维矩阵,所以需要转成二维矩阵
            //那我的实现要改一下,最后也不需要path吧,直接存就好
            //对于SKINNY来说，tablesize可以看作是sbox的大小？因为wordsize等于sboxsize，那么table的值也有了
            BPTCalculator bpt(iterM->first, iterM->second,  Ffm[iterM->first]);
            //计算bpt表格 true表示计算整数;false表示计算小数[3位],可以从文件中读取生成的BPT
            bpt.calculateBranchingTable(true);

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
        this->pathSuffix += "/";
    }
//通过检查 S 盒中的每个元素是否唯一来确定 S 盒是否为单射。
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
        //得到输入位数
        sboxInputSize[name] = int(log2(sbox.size()));
        // 统计 S 盒中每个输出值的出现次数。
        map<int, int> sboxMap;
        for (int & i : sbox) {
            sboxMap[i]++;
        }
        sboxOutputSize[name] = int(log2(sboxMap.size()));
    }
// 判断是否是常数 （可能有问题
    //判断给定的三地址码（ThreeAddressNodePtr）是否表示常量，并返回布尔值 true 或 false。
    bool isConstant(ThreeAddressNodePtr threeAddressNodePtr) {
        //获取三地址码的左操作数（left）和右操作数（right）节点。这是因为三地址码通常是一个形式如 x = y op z，其中 y 和 z 是操作数。
        ThreeAddressNodePtr left = threeAddressNodePtr->getLhs();
        ThreeAddressNodePtr right = threeAddressNodePtr->getRhs();
        // 判断左操作数是否存在，并且它的节点名是否已经存在于 constantTan（一个存储常量节点名称的列表）中。
        // 如果是常量，将当前节点名加入 constantTan 并返回 true。
        if (left and std::find(this->constantTan.begin(), this->constantTan.end(), left->getNodeName()) != this->constantTan.end()) {
            constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }
        // 判断右操作数是否存在，并且它的节点名是否已经存在于 constantTan 中。 如果是常量，加入 constantTan 并返回 true。
        if (right and std::find(this->constantTan.begin(), this->constantTan.end(), right->getNodeName()) != this->constantTan.end()) {
            constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }
        // 如果节点名包含子字符串 "_symbol_"（如 _symbol_x），则认为该节点是一个常量。要加入constantTan
        if (threeAddressNodePtr->getNodeName().find("_symbol_", 0) != std::string::npos) {
            this->constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }

        // 数字常量：
        // 通过检查节点名的每个字符是否是数字来判断节点名是否为数字常量。
        // 统计名称里数字的数量
        int counter = 0;
        for (auto c : threeAddressNodePtr->getNodeName()) {
            if (48 <= c and c <= 57) {
                counter++;
            }
        }
        //如果节点名由纯数字组成，则认为这是一个常量。 如果是常量，加入 constantTan 并返回 true。
        if (counter == threeAddressNodePtr->getNodeName().size()) {
            this->constantTan.push_back(threeAddressNodePtr->getNodeName());
            return true;
        }
        // 如果左操作数存在，并且当前操作符是 SYMBOLINDEX（表示某个符号的索引），且左操作数的类型是参数（PARAMETER），则认为该节点表示常量。
        if (left) {
            if ((threeAddressNodePtr->getOp() == ASTNode::SYMBOLINDEX and left->getNodeType() == NodeType::PARAMETER)) {
                this->constantTan.push_back(threeAddressNodePtr->getNodeName());
                return true;
            }
        }

        return false;
    }
//目的是从给定的三地址码节点（input）中提取索引，并返回这些索引的向量（std::vector<int>）。
//函数的核心是根据不同的操作类型（TOUINT 或 BOXINDEX）解析节点和它们的左、右操作数，提取出相关的索引信息。
    std::vector<int> extIdxFromTOUINTorBOXINDEX(const ThreeAddressNodePtr& input) {
        std::vector<int> extIdx;
        // 首先通过检查 input->getOp() 来判断输入节点的操作类型。根据操作类型，函数会执行不同的逻辑。
        //表示将一个值转换为 uint 类型
        if (input->getOp() == ASTNode::TOUINT) {
            // 首先获取 input 节点的左操作数（left）
            ThreeAddressNodePtr left = input->getLhs();
            // 如果是BOXINDEX，函数进入一个 while 循环，逐步解析左操作数直到不再是 BOXINDEX。
            while (left->getOp() == ASTNode::BOXINDEX) {
                // 通过 left->getLhs()->getNodeName() 获取左操作数的节点名，如果该节点名已经存在于 tanNameMxIndex 中，则从中获取相应的索引并推送到 extIdx 中。
                if (tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                    extIdx.push_back(tanNameMxIndex.find(left->getLhs()->getNodeName())->second);
                    left = left->getRhs();
                }
                else if (!rtnIdxSave.empty()) {
                    // 如果节点名没有被找到，程序从 rtnIdxSave 中获取一个值（如果 rtnIdxSave 非空），并更新 tanNameMxIndex。如果 rtnIdxSave 为空，则使用 xCounter 生成新的索引。
                    tanNameMxIndex[left->getLhs()->getNodeName()] = rtnIdxSave.front();
                    extIdx.push_back(rtnIdxSave.front());
                    rtnIdxSave.erase(rtnIdxSave.cbegin());
                    left = left->getRhs();
                } else {
                    // 如果 rtnIdxSave 为空，则使用 xCounter 生成新的索引。
                    tanNameMxIndex[left->getLhs()->getNodeName()] = xCounter;
                    extIdx.push_back(xCounter);
                    xCounter++;
                    // 继续处理右操作数，直到左操作数不再是 BOXINDEX。
                    left = left->getRhs();
                }
            }
            // 如果 rtnIdxSave 不为空，则使用其第一个元素，并更新 tanNameMxIndex 和 extIdx。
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
        } //如果是boxindex
        else if (input->getOp() == ASTNode::BOXINDEX) {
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
        }
        // nullptr 检查失败：在某些 if 语句中，程序检查了 left->getLhs() 和 left->getRhs() 是否为空，确保在访问它们之前不会出现空指针异常。然而，如果这些指针未正确初始化，仍然会导致崩溃。
        // 原因：确保传入的节点结构正确，避免空指针错误。
        // tanNameMxIndex 和 rtnIdxSave 的错误管理：如果 tanNameMxIndex 或 rtnIdxSave 中的数据管理不当（如数据不一致或未及时更新），可能导致意外行为，甚至崩溃。
        else assert(false);
        return extIdx;
    }
//左右循环移位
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

};


#endif //EASYBC_TruncDiffBPTSBMILP_H






























