//
// Created by Septi on 5/22/2023.
//

#include "truncatedDifferential/TruncatedDiffSBMILP.h"

extern std::map<std::string, std::vector<int>> allBox;
extern std::map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern std::map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;

// 使用初始化列表的好处是可以避免在构造函数体内再次赋值,提高了初始化的效率。对于一些必须在初始化时赋值的成员变量,初始化列表也是唯一的方式。
TruncatedDiffSBMILP::TruncatedDiffSBMILP(std::vector<ProcedureHPtr> procedureHs, std::string target, std::string mode, int redMode)
        : procedureHs(std::move(procedureHs)), target(move(target)), mode(move(mode)), redMode(redMode) {
    this->Box = allBox;
    this->cipherName = ::cipherName;
}


void TruncatedDiffSBMILP::MGR() {
    preprocess(pboxM, Ffm);

    this->finalResults.clear();
    this->finalClockTime.clear();
    this->finalTimeTime.clear();

    this->pathPrefix += target + "/";
    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix;
    this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix;
    this->diffCharacteristicPath = this->pathPrefix + "differentialCharacteristics/" + this->pathSuffix;
    system(("mkdir -p " + this->modelPath).c_str());
    system(("mkdir -p " + this->resultsPath).c_str());
    system(("mkdir -p " + this->diffCharacteristicPath).c_str());
    this->finalResultsPath = this->resultsPath + this->cipherName + "_FinalResults.txt";
    system(("touch " + this->finalResultsPath).c_str());
//从开始轮到结束轮
    for (int i = this->startRound; i <= this->endRound; ++i) {
        //退出
        if (this->securityFlag)
            break;

        this->currentRound = i;
        std::cout << "\n **************** CURRENT MAX ROUOND : " << this->currentRound << "  **************** \n" << std::endl;
        // 模型 结果 差分路线的路径
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_model.lp";
        this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_results.txt";
        system(("touch " + this->modelPath).c_str());
        system(("touch " + this->resultsPath).c_str());
        this->diffCharacteristicPath = this->pathPrefix + "differentialCharacteristics/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_differential_characteristic.txt";
        system(("touch " + this->diffCharacteristicPath).c_str());

        system(("rm " + this->modelPath).c_str());
        if (this->target == "cryptanalysisTruncatedDifferencial")
            cryptanalysis();
        else if (this->target == "evaluation")
            evaluation();
        else
            assert(false);

        vector<double> finalTotalRoundClockTime;// 存储每轮求解的CPU时钟时间
        vector<double> finalTotalRoundTimeTime;// 存储每轮求解的实际时间
        clock_t startTime, endTime;
        startTime = clock();
        time_t star_time = 0, end_time;
        star_time = time(NULL);
        solver();
        endTime = clock();
        end_time = time(NULL);
        double clockTime = (double)(endTime - startTime) / CLOCKS_PER_SEC;
        double timeTime = difftime( end_time, star_time);
        finalTotalRoundClockTime.push_back(clockTime);
        finalTotalRoundTimeTime.push_back(timeTime);

        this->tanNameMxIndex.clear();//防止重复
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();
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
        std::ofstream fResults(this->finalResultsPath, std::ios::trunc);
        if (!fResults){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            if (this->target == "cryptanalysisTruncatedDifferencial") {
                fResults << " ***************** FINAL RESULTS ***************** \n\n";
                for (int j = 0; j < this->finalResults.size(); ++j) {
                    fResults << "Results Of " << j + 1 << " Rounds : \n";
                    fResults << "\tObj : " << this->finalResults[j] << "\n";
                    fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                    fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                }
                fResults << " ***************** FINAL RESULTS ***************** \n";
            } else if (this->target == "evaluation") {
                fResults << "-------------------------- FINAL RESULTS -------------------------- \n\n";
                // this->securityRoundNumBound 代表 密码被认为是安全的最小轮数。
                for (int j = 0; j <= this->finalResults.size(); ++j) {
                    if (j == this->securityRoundNumBound - 1) {
                        fResults << "\n****************************************************************\n";
                        fResults << "the block cipher is security enough when the round number is : " << j + 1 << "\n";
                        fResults << "****************************************************************\n\n\n\n";

                        fResults << "***************** Results Of " << j + 1 << " Rounds *****************\n";
                        // targetNdiffOrPr: 达到安全阈值所需的活跃 S-box 数
                        fResults << "\tnumber of target active sboxes for security bounding : " << this->targetNdiffOrPr << "\n";
                        fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                        fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                        fResults << "\ttotalRoundClockTime : " << finalTotalRoundClockTime[j] << "\n";
                        fResults << "\ttotalRoundTimeTime : " << finalTotalRoundTimeTime[j] << "\n\n\n";
                    } else {
                        fResults << "***************** Results Of " << j + 1 << " Rounds *****************\n";
                        fResults << "\tnumber of active sboxes : " << this->finalResults[j] << "\n";
                        fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                        fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                        fResults << "\ttotalRoundClockTime : " << finalTotalRoundClockTime[j] << "\n";
                        fResults << "\ttotalRoundTimeTime : " << finalTotalRoundTimeTime[j] << "\n\n\n";
                    }
                }
                fResults << " -------------------------- FINAL RESULTS -------------------------- \n";
            }
            fResults.close();
        }
    }
    if (target == "cryptanalysisTruncatedDifferencial") {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i) {
            std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
            std::cout << "\tObj : " << this->finalResults[i] << std::endl;
            std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
            std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
        }
        std::cout << " ***************** FINAL RESULTS ***************** \n" << std::endl;
    } else if (target == "evaluation") {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i) {
            if (i == this->securityRoundNumBound - 1) {
                std::cout << "\n\n****************************************************************" << std::endl;
                std::cout << "the block cipher is security enough when the round number is : " << i + 1 << std::endl;
                std::cout << "****************************************************************\n\n\n" << std::endl;

                std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
                std::cout << "\tnumber of target active sboxes for security bounding : " << this->targetNdiffOrPr << "\n";
                std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
                std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
            } else {
                std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
                std::cout << "\tnumber of active sboxes : " << this->finalResults[i] << std::endl;
                std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
                std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
            }
        }
        std::cout << " ***************** FINAL RESULTS ***************** \n" << std::endl;
    }
}


void TruncatedDiffSBMILP::cryptanalysis() {
    //根据程序生成模型
    programGenModel();
    //读取model
    std::ifstream file;
    file.open(this->modelPath);
    std::string model,line;
    while (getline(file, line)) {model += line + "\n";}
    file.close();

    if (model != "") {
        // 以覆盖模式打开文件
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target) {
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            //重载了<< 直接输出大文件中 把之前生成的模型给重新覆盖了 why
            target << "Minimize\n";
            //活跃s盒
            if (this->mode == "AS") {
                for (int i = 1; i < this->ACounter; ++i) {
                    target << "A" << i;
                    if (i != this->ACounter - 1) target << " + ";
                }
            } else if (this->mode == "DC") {
                if (!this->sboxExtWeighted.empty()) {
                    // 使用带权重的S盒
                    for (int i = 1; i < this->PCounter; i += this->sboxExtWeighted.size()) {
                        int k = 0;
                        for (auto weight: this->sboxExtWeighted) {
                            if (weight != 1)
                                target << weight << " P" << i + k;
                            else
                                target << "P" << i + k;
                            if (i + k != this->PCounter - 1) target << " + ";
                            k++;
                        }
                    }
                } else {
                    // 不带权重的简单模型
                    for (int i = 1; i < this->PCounter; i ++) {
                        target << "P" << i;
                        if (i != this->PCounter - 1) target << " + ";
                    }
                }
            }
            target << "\n" << "Subject To\n";

            if (this->speedup1) {
                // 遍历差分特征数组（除最后一个）
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    // 遍历每个特征中的所有索引
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        // 构建约束表达式
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << "x" << std::to_string(this->differentialCharacteristic[j][k]) << " + ";
                        else
                            target << "x" << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    // 如果特征非空，添加大于等于1的约束
                    if (this->differentialCharacteristic[j].size() > 0) target << " >= 1\n";
                }
            } else {
                // 遍历所有块大小的索引
                for (int i = 0; i < this->blockSize; ++i) {
                    if (i != this->blockSize - 1)
                        target << "x" << std::to_string(i + 1) << " + ";
                    else
                        target << "x" << std::to_string(i + 1);
                }
                target << " >= 1\n";
            }

            if (this->speedup2) {
                if (this->mode == "AS") {
                    // 第一组约束
                    for (int i = 0; i < this->finalResults.size(); ++i) {
                        // 从后向前生成约束
                        for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                            // 处理每轮的A计数器
                            for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                                target << "A" << this->allRoundACounters[j][k];
                                if (k != this->allRoundACounters[j].size() - 1) target << " + ";
                            }
                            if (j != this->currentRound - 1) target << " + ";
                        }
                        target << " - " << this->finalResults[i] << " >= 0\n";
                    }
                    // 第二组约束
                    for (int i = 0; i < this->finalResults.size(); ++i) {
                        //todo 为什么j要这样循环啊
                        for (int j = 0; j < i + 1; ++j) {
                            for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                                target << "A" << this->allRoundACounters[j][k];
                                if (k != this->allRoundACounters[j].size() - 1) target << " + ";
                            }
                            if (j != i) target << " + ";
                        }
                        target << " - " << this->finalResults[i] << " >= 0\n";
                    }
                } else if (this->mode == "DC") {
                    // DC模式（带权重）
                    if (!this->sboxExtWeighted.empty()) {
                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); k += this->sboxExtWeighted.size()) {
                                    int p = 0;
                                    for (auto weight: this->sboxExtWeighted) {
                                        if (weight != 1) {
                                            target << std::to_string(weight) << " P" << this->allRoundPCounters[j][k + p];
                                        } else {
                                            target << "P" << this->allRoundPCounters[j][k + p];
                                        }
                                        if (k + p != this->allRoundPCounters[j].size() - 1) target << " + ";
                                        p++;
                                    }
                                }
                                if (j != this->currentRound - 1) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }

                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = 0; j < i + 1; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); k += this->sboxExtWeighted.size()) {
                                    int p = 0;
                                    for (auto weight: this->sboxExtWeighted) {
                                        if (weight != 1) {
                                            target << std::to_string(weight) << " P" << this->allRoundPCounters[j][k + p];
                                        } else {
                                            target << "P" << this->allRoundPCounters[j][k + p];
                                        }
                                        if (k + p != this->allRoundPCounters[j].size() - 1) target << " + ";
                                        p++;
                                    }
                                }
                                if (j != i) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }
                    } else {
                        // 无权重的DC模式

                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); ++k) {
                                    target << "P" << this->allRoundPCounters[j][k];
                                    if (k != this->allRoundPCounters[j].size() - 1) target << " + ";
                                }
                                if (j != this->currentRound - 1) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }

                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = 0; j < i + 1; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); ++k) {
                                    target << "P" << this->allRoundPCounters[j][k];
                                    if (k != this->allRoundPCounters[j].size() - 1) target << " + ";
                                }
                                if (j != i) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }


                    }
                }
            }

            target << model;
            target << "x0 = 0\n";

        }
        target.close();
    }
    std::ofstream binary(this->modelPath, std::ios::app);
    if (!binary) {
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        // 二进制变量声明
        binary << "Binary\n";
        // 基于ILPFlag选择不同的x变量范围
        if (this->ILPFlag) {
            // 声明所有x变量为二进制
            for (int i = 1; i < this->xCounter; ++i)
                binary << "x" << i << "\n";
        } else {
            // 只声明blockSize范围内的x变量
            for (int i = 1; i < blockSize + 1; ++i) {
                binary << "x" << i << "\n";
            }
        }
        // 声明d变量为二进制
        for (int i = 1; i < this->dCounter; ++i)
            binary << "d" << i << "\n";
        if (this->mode == "AS") {
            for (int i = 1; i < this->ACounter; ++i)
                binary << "A" << i << "\n";
        } else if (this->mode == "DC") {
            for (int i = 1; i < this->PCounter; ++i)
                binary << "P" << i << "\n";
        }
        for (int i = 1; i < this->fCounter; ++i)
            binary << "f" << i << "\n";
        binary << "General\n";
        for (int i = 0; i < this->yCounter; ++i)
            binary << "y" << i << "\n";
        binary << "End";
        binary.close();
    }
}

//除了增加了Ndiff外，都和cryptanalysis一样
void TruncatedDiffSBMILP::evaluation() {
    if (this->evaluationSize == 0)
        this->evaluationSize = this->blockSize;//每轮处理的block大小

    if (this->mode == "AS") {
        this->targetNdiffOrPr = int(ceil(this->currentRound * ((this->evaluationSize / this->sboxMDP) / this->totalRoundNum))) - 1;
    } else if (this->mode == "DC") {
        this->targetNdiffOrPr = int(ceil(this->currentRound * (this->evaluationSize / this->totalRoundNum))) - 1;

        if (this->cipherName == "GIFT_128" or this->cipherName == "GIFT_64")
            this->targetNdiffOrPr = int(this->currentRound * this->evaluationSize / this->totalRoundNum * 200);
    }

    programGenModel();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model,line;
    while (getline(file, line)) {model += line + "\n";}
    file.close();

    if (model != "") {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target) {
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            target << "Subject To\n";
            if (this->mode == "AS") {
                for (int i = 1; i < this->ACounter; ++i) {
                    target << "A" << i;
                    if (i != this->ACounter - 1) target << " + ";
                }
            } else if (this->mode == "DC") {
                if (!this->sboxExtWeighted.empty()) {
                    for (int i = 1; i < this->PCounter; i += this->sboxExtWeighted.size()) {
                        int k = 0;
                        for (auto weight: this->sboxExtWeighted) {
                            if (weight != 1)
                                target << weight << " P" << i + k;
                            else
                                target << "P" << i + k;
                            if (i + k != this->PCounter - 1) target << " + ";
                            k++;
                        }
                    }
                } else {
                    for (int i = 1; i < this->PCounter; i ++) {
                        target << "P" << i;
                        if (i != this->PCounter - 1) target << " + ";
                    }
                }
            }
            target << " <= " << this->targetNdiffOrPr << "\n";

            if (this->speedup1) {
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << "x" << std::to_string(this->differentialCharacteristic[j][k]) << " + ";
                        else
                            target << "x" << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    if (this->differentialCharacteristic[j].size() > 0) target << " >= 1\n";
                }
            } else {
                for (int i = 0; i < this->blockSize; ++i) {
                    if (i != this->blockSize - 1)
                        target << "x" << std::to_string(i + 1) << " + ";
                    else
                        target << "x" << std::to_string(i + 1);
                }
                target << " >= 1\n";
            }

            if (this->speedup2) {
                if (this->mode == "AS") {
                    for (int i = 0; i < this->finalResults.size(); ++i) {
                        for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                            for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                                target << "A" << this->allRoundACounters[j][k];
                                if (k != this->allRoundACounters[j].size() - 1) target << " + ";
                            }
                            if (j != this->currentRound - 1) target << " + ";
                        }
                        target << " - " << this->finalResults[i] << " >= 0\n";
                    }

                    for (int i = 0; i < this->finalResults.size(); ++i) {
                        for (int j = 0; j < i + 1; ++j) {
                            for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                                target << "A" << this->allRoundACounters[j][k];
                                if (k != this->allRoundACounters[j].size() - 1) target << " + ";
                            }
                            if (j != i) target << " + ";
                        }
                        target << " - " << this->finalResults[i] << " >= 0\n";
                    }
                } else if (this->mode == "DC") {
                    if (!this->sboxExtWeighted.empty()) {
                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); k += this->sboxExtWeighted.size()) {
                                    int p = 0;
                                    for (auto weight: this->sboxExtWeighted) {
                                        if (weight != 1) {
                                            target << std::to_string(weight) << " P" << this->allRoundPCounters[j][k + p];
                                        } else {
                                            target << "P" << this->allRoundPCounters[j][k + p];
                                        }
                                        if (k + p != this->allRoundPCounters[j].size() - 1) target << " + ";
                                        p++;
                                    }
                                }
                                if (j != this->currentRound - 1) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }

                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = 0; j < i + 1; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); k += this->sboxExtWeighted.size()) {
                                    int p = 0;
                                    for (auto weight: this->sboxExtWeighted) {
                                        if (weight != 1) {
                                            target << std::to_string(weight) << " P" << this->allRoundPCounters[j][k + p];
                                        } else {
                                            target << "P" << this->allRoundPCounters[j][k + p];
                                        }
                                        if (k + p != this->allRoundPCounters[j].size() - 1) target << " + ";
                                        p++;
                                    }
                                }
                                if (j != i) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }
                    } else {


                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); ++k) {
                                    target << "P" << this->allRoundPCounters[j][k];
                                    if (k != this->allRoundPCounters[j].size() - 1) target << " + ";
                                }
                                if (j != this->currentRound - 1) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }

                        for (int i = 0; i < this->finalResults.size(); ++i) {
                            for (int j = 0; j < i + 1; ++j) {
                                for (int k = 0; k < this->allRoundPCounters[j].size(); ++k) {
                                    target << "P" << this->allRoundPCounters[j][k];
                                    if (k != this->allRoundPCounters[j].size() - 1) target << " + ";
                                }
                                if (j != i) target << " + ";
                            }
                            target << " - " << this->finalResults[i] << " >= 0\n";
                        }


                    }

                }
            }

            target << model;
            target << "x0 = 0\n";

        }
        target.close();
    }
    std::ofstream binary(this->modelPath, std::ios::app);
    if (!binary) {
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        binary << "Binary\n";
        if (this->ILPFlag) {
            for (int i = 1; i < this->xCounter; ++i)
                binary << "x" << i << "\n";
        } else {
            for (int i = 1; i < blockSize + 1; ++i) {
                binary << "x" << i << "\n";
            }
        }
        for (int i = 1; i < this->dCounter; ++i)
            binary << "d" << i << "\n";
        if (this->mode == "AS") {
            for (int i = 1; i < this->ACounter; ++i)
                binary << "A" << i << "\n";
        } else if (this->mode == "DC") {
            for (int i = 1; i < this->PCounter; ++i)
                binary << "P" << i << "\n";
        }
        for (int i = 1; i < this->fCounter; ++i)
            binary << "f" << i << "\n";
        binary << "General\n";
        for (int i = 0; i < this->yCounter; ++i)
            binary << "y" << i << "\n";
        binary << "End";
        binary.close();
    }
}


void TruncatedDiffSBMILP::solver() {
    // 初始化计时器
    clock_t startTime, endTime;
    startTime = clock();
    time_t star_time = 0, end_time;
    star_time = time(NULL);

    // 创建Gurobi环境
    GRBEnv env = GRBEnv(true);
    // 设置线程数
    env.set(GRB_IntParam_Threads, this->gurobiThreads);
    env.start();

    // 从文件加载模型
    GRBModel model = GRBModel(env, modelPath);
    // 设置求解时间限制
    model.set(GRB_DoubleParam_TimeLimit, this->gurobiTimer);
    // 开始优化求解
    model.optimize();
    endTime = clock();
    end_time = time(NULL);
    // 获取求解状态
    int optimstatus = model.get(GRB_IntAttr_Status);
    int result = 0;
    // 计算求解时间
    double clockTime = (double)(endTime - startTime) / CLOCKS_PER_SEC;
    double timeTime = difftime( end_time, star_time);

    if (this->target == "cryptanalysisTruncatedDifferencial") {
        if (optimstatus == 2) {// 求解成功
            // 获取目标函数值
            result = model.get(GRB_DoubleAttr_ObjVal);
            // 写入结果文件
            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << result << "\n";
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";

            // 存储所有变量的结果
            map<std::string, int> dcVarMaps;
            GRBVar *a = model.getVars();
            int varNum = model.get(GRB_IntAttr_NumVars);
            // 遍历所有变量并保存结果
            for (int i = 0; i < varNum; ++i) {
                f << a[i].get(GRB_StringAttr_VarName) << " = " << a[i].get(GRB_DoubleAttr_X) << "\n";
                dcVarMaps[a[i].get(GRB_StringAttr_VarName)] = int(a[i].get(GRB_DoubleAttr_X));
            }
            f.close();
            //写入文件
            std::ofstream dcs(this->diffCharacteristicPath, std::ios::trunc);
            if (!dcs){
                std::cout << "Wrong file path ! " << std::endl;
            } else {
                // 遍历所有差分特征
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j) {
                    // 标记输入/输出差分
                    if (j%2 == 0)
                        dcs << j/2 << "-th input difference\n";
                    else
                        dcs << (j-1)/2 << "-th output difference\n";
                    // 输出差分值
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        dcs << dcVarMaps["x" + std::to_string(this->differentialCharacteristic[j][k])];
                        // 每8个值添加一个空格
                        if ((k+1)%8 == 0)
                            dcs << " ";
                        if (k == this->differentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
            }
            dcs.close();

            std::cout << "***********************************" << std::endl;
            std::cout << "      Obj is  : " << result << std::endl;
            std::cout << "***********************************" << std::endl;
            this->finalResults.push_back(result);
            this->finalClockTime.push_back(clockTime);
            this->finalTimeTime.push_back(timeTime);
        } else if (optimstatus == 3) {// 模型不可行
            std::cout << "************************* THE CONSTRUCTED MODEL ARE INFEASIBLE *************************" << std::endl;
        }
    } else if (this->target == "evaluation") {
        // 求解成功的情况
        if (optimstatus == 2) {
            // 1. 写入基本结果
            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << this->targetNdiffOrPr << "\n"; // 目标差分或概率
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";
            // 2. 存储所有变量的取值
            map<std::string, int> dcVarMaps;
            GRBVar *a = model.getVars();
            int varNum = model.get(GRB_IntAttr_NumVars);
            for (int i = 0; i < varNum; ++i) {
                f << a[i].get(GRB_StringAttr_VarName) << " = " << a[i].get(GRB_DoubleAttr_X) << "\n";
                dcVarMaps[a[i].get(GRB_StringAttr_VarName)] = int(a[i].get(GRB_DoubleAttr_X));
            }
            f.close();

            std::ofstream dcs(this->diffCharacteristicPath, std::ios::trunc);
            if (!dcs){
                std::cout << "Wrong file path ! " << std::endl;
            } else {
                // 逐轮输出差分特征
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j) {
                    // 标记输入/输出差分
                    if (j%2 == 0)
                        dcs << j/2 << "-th input difference\n";
                    else
                        dcs << (j-1)/2 << "-th output difference\n";
                    // 输出每轮的差分值
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        dcs << dcVarMaps["x" + std::to_string(this->differentialCharacteristic[j][k])];
                        // 每8位添加空格
                        if ((k+1)%8 == 0)
                            dcs << " ";
                        if (k == this->differentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
            }
            dcs.close();

            std::cout << "***********************************" << std::endl;
            std::cout << "      number of active sboxes  : " << this->targetNdiffOrPr << std::endl;
            std::cout << "      clockTime is  : " << clockTime << std::endl;
            std::cout << "      timeTime is  : " << timeTime << std::endl;
            std::cout << "***********************************" << std::endl;
            this->finalResults.push_back(this->targetNdiffOrPr);
            this->finalClockTime.push_back(clockTime);
            this->finalTimeTime.push_back(timeTime);
        }
        // 不可行情况表示密码算法安全
        else if (optimstatus == 3) {
            // 设置安全标志
            this->securityFlag = true;
            this->securityRoundNumBound = this->currentRound;
            // 输出安全性结论
            std::cout << "\n\n\n****************************************************************" << std::endl;
            std::cout << "the block cipher is security enough when the round number is : "
                      << this->currentRound << std::endl;
            std::cout << "****************************************************************\n\n\n" << std::endl;
            // 记录评估时间
            std::cout << "***********************************" << std::endl;
            std::cout << "      clockTime is  : " << clockTime << std::endl;
            std::cout << "      timeTime is  : " << timeTime << std::endl;
            std::cout << "***********************************" << std::endl;
            this->finalClockTime.push_back(clockTime);
            this->finalTimeTime.push_back(timeTime);

            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";
            f.close();

        }
        else
            std::cout << "optimstatus : " << optimstatus << std::endl;
    }
}

//生成针对差分特性求解的整数线性规划模型 分析给定的密码cl文件
//每一轮都执行一次
void TruncatedDiffSBMILP::programGenModel() {
    // 获取当前轮次
    int roundCounter = this->currentRound;

    // 遍历所有过程  procedureHs是什么
    for (const auto& proc : this->procedureHs) {
        // 找到名为 "main" 的过程
        if (proc->getName() == "main") {
            // 定义标志和计数器
            std::string roundFuncId;
            bool newRoundFlag = false;
            int tempSizeCounter = 0;
            int roundFlag = false, modelCheckFlag = true;

            // 遍历 main 过程的所有元素
            for (const auto& ele : proc->getBlock()) {
                // 如果遇到 UINT 类型的左值,说明开始新的一轮
                if (ele->getLhs()->getNodeType() == UINT) {
                    newRoundFlag = true;
                    //第几轮的名字是rndParamR？
                    this->rndParamR = stoi(ele->getLhs()->getNodeName());
                    continue;
                }

                // 如果是新的一轮且轮次大于 0
                if (newRoundFlag and roundCounter > 0) {
                    // 记录 "plaintext_push" 的数量 ?
                    if (ele->getNodeName() == "plaintext_push")
                        tempSizeCounter++;
                    // 如果遇到函数调用
                    if (ele->getOp() == ASTNode::CALL) {
                        // 记录块大小
                        this->blockSize = tempSizeCounter;
                        tempSizeCounter = 0;
                        // 获取函数名
                        roundFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
                        // 查找该函数
                        for (const auto& tproc : this->procedureHs) {
                            if (tproc->getName() == roundFuncId) {
                                // 生成该轮次的模型
                                roundFunctionGenModel(tproc);
                                // 记录 A 计数器和 P 计数器的变化
                                if (this->mode == "AS") {
                                    // 记录上一轮 A 计数器（S盒）的起始值
                                    int startACounter = this->lastRoundACounter;
                                    // 记录当前轮次 A 计数器的结束值
                                    int endACounter = this->ACounter;
                                    // 更新 lastRoundACounter 为当前轮次的 ACounter 值
                                    this->lastRoundACounter = this->ACounter;

                                    // 创建一个存储当前轮次 A 计数器变化的向量
                                    std::vector<int> roundACounter;
                                    // 将上一轮到当前轮次的 A 计数器值全部添加到 roundACounter 中
                                    for (int i = startACounter; i < endACounter; ++i) {
                                        roundACounter.push_back(i);
                                    }
                                    // 将当前轮次的 A 计数器变化情况添加到 allRoundACounters 中
                                    this->allRoundACounters.push_back(roundACounter);
                                } else if (this->mode == "DC") {
                                    int startPCounter = this->lastRoundPCounter;
                                    int endPCounter = this->PCounter;
                                    this->lastRoundPCounter = this->PCounter;
                                    std::vector<int> roundPCounter;
                                    for (int i = startPCounter; i < endPCounter; ++i) {
                                        roundPCounter.push_back(i);
                                    }
                                    this->allRoundPCounters.push_back(roundPCounter);
                                }
                                roundFlag = true;
                                break;
                            }
                        }
                        newRoundFlag = false;
                        roundCounter--;
                    }
                }

                // 如果有新的一轮且模型检查标志为真
                if (roundFlag and modelCheckFlag) {
                    // 读取模型文件
                    std::ifstream file;
                    file.open(this->modelPath);
                    std::string model, line;
                    while (getline(file, line)) {model += line + "\n";}
                    file.close();

                    // 如果模型文件为空,说明是新一轮,需要初始化一些计数器
                    if (model == "Subject To\n") {
                        this->tanNameMxIndex.clear();
                        this->rtnMxIndex.clear();
                        this->rtnIdxSave.clear();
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
                        roundFlag = false;
                        this->differentialCharacteristic.clear();
                    } else
                        modelCheckFlag = false;
                }
            }
            break;
        }
    }
}

//轮函数模型生成
void TruncatedDiffSBMILP::roundFunctionGenModel(const ProcedureHPtr &procedureH) {
    this->constantTan.clear();
    this->consTanNameMxVal.clear();

    this->consTanNameMxVal[procedureH->getParameters().at(0).at(0)->getNodeName()] = this->rndParamR;
    this->constantTan.push_back(procedureH->getParameters().at(0).at(0)->getNodeName());
    //keyId 是一个从第二个参数的第一个节点名称中提取的子字符串，通常这个子字符串是节点名称中的一部分，可能用于某种进一步的操作或匹配。
    std::string keyId = procedureH->getParameters().at(1).at(0)->getNodeName().substr(0, procedureH->getParameters().at(1).at(0)->getNodeName().find("0"));

    // 根据 rtnIdxSave 容器是否为空，来决定如何更新 tanNameMxIndex 和 differentialCharacteristic
    if (!this->rtnIdxSave.empty()) {
        //获取 procedureH 对象的第 3 个参数列表（假设 getParameters() 返回的是一个二维容器），at(2) 访问第三个元素。
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
            this->tanNameMxIndex[procedureH->getParameters().at(2).at(i)->getNodeName()] = this->rtnIdxSave[i];
        this->rtnIdxSave.clear();
        this->rtnMxIndex.clear();
    } else {
        //记录有多少个变量x 输入的input 映射为 xcounter名 比如present64就是64个 input从0开始，x从1开始
        for (const auto & i : procedureH->getParameters().at(2)) {
            this->tanNameMxIndex[i->getNodeName()] = this->xCounter;
            this->xCounter++;
        }
        //输入的x 个
        std::vector<int> inputC;
        for (int i = 1; i < this->xCounter; ++i) {
            inputC.push_back(i);
        }
        //将 inputC 容器作为一个元素加入 differentialCharacteristic 容器
        this->differentialCharacteristic.push_back(inputC);
    }

    bool functionCallFlag;
    // block中是所有的变量 首先是node？输入 64是 然后sbox 然后pbox
    //输入是input和key xor
    //sbox是sbox对应的建模
    for (int i = 0; i < procedureH->getBlock().size(); ++i) {
        functionCallFlag = false;
        ThreeAddressNodePtr ele = procedureH->getBlock().at(i);

        if (ele->getOp() == ASTNode::XOR) {
            //左右都不包含keyid("key_") 同时左右都不为常量 再执行xor建模
            //但是lhs一定含有keyid的
            if (ele->getLhs()->getNodeName().find(keyId) != std::string::npos or ele->getRhs()->getNodeName().find(keyId) != std::string::npos) {}
            else if (this->isConstant(ele->getLhs()) or this->isConstant(ele->getRhs())) {}
            else {
                functionCallFlag = true;//调用时
                XORGenModel(ele->getLhs(), ele->getRhs(), ele, false);
            }
        } else if (ele->getOp() == ASTNode::AND or ele->getOp() == ASTNode::OR) {
            functionCallFlag = true;
            ANDandORGenModel(ele->getLhs(), ele->getRhs(), ele, false);
        } else if (ele->getOp() == ASTNode::BOXOP) {
            functionCallFlag = true;
            if (ele->getLhs()->getNodeName().substr(0, 4) == "sbox") {
                SboxGenModel(ele->getLhs(), ele->getRhs(), ele);
            } else if (ele->getLhs()->getNodeName().substr(0, 4) == "pbox") {
                PboxGenModel(ele->getLhs(), ele->getRhs(), ele);
            }
        }
        else if (ele->getOp() == ASTNode::ADD) {
            functionCallFlag = true;
            //获取输出名称(去掉最后的下划线及之后部分)
            std::string outputName = ele->getNodeName().substr(0, ele->getNodeName().find_last_of("_"));
            std::vector<ThreeAddressNodePtr> input1, input2, output;
            while (true) {
                // 保存当前加法操作的左右操作数和输出
                input1.push_back(ele->getLhs());
                input2.push_back(ele->getRhs());
                output.push_back(ele);
                i++; // 移到下一条指令
                // 到达过程块末尾
                if (i == procedureH->getBlock().size()) {
                    i--;
                    break;
                }
                // 获取下一条指令
                ele = procedureH->getBlock().at(i);
                // 检查是否是同一系列的加法操作
                if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                    continue;
                else {
                    i--;
                    break;
                }
            }
            // 生成模型：
            ADDandMINUSGenModel(input1, input2, output, 1, false);
        }
        else if (ele->getOp() == ASTNode::MINUS) {
            // 第一个判断：跳过包含无符号整数的操作。一定要包含减号
            if (ele->getLhs()->getNodeType() == NodeType::UINT or ele->getRhs()->getNodeType() == NodeType::UINT) {
                continue;
            }
            // 第二个判断：检查操作数是否为常量
            if (isConstant(ele->getLhs()) or isConstant(ele->getRhs())) {

            }
            else {
                functionCallFlag = true;
                std::string outputName = ele->getNodeName().substr(0, ele->getNodeName().find_last_of("_"));
                std::vector<ThreeAddressNodePtr> input1, input2, output;
                while (true) {
                    // 添加当前节点的操作数和输出
                    input1.push_back(ele->getLhs());
                    input2.push_back(ele->getRhs());
                    output.push_back(ele);
                    i++;
                    // 检查是否到达块的末尾
                    if (i == procedureH->getBlock().size()) {
                        i--;
                        break;
                    }
                    // 获取下一个元素
                    ele = procedureH->getBlock().at(i);
                    std::string  aaa = ele->getNodeName().substr(0, outputName.size());
                    //为什么下一个还是检查加法？不应该是减法minus吗
                    if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                        continue;
                    else {
                        i--;
                        break;
                    }
                }
                ADDandMINUSGenModel(input1, input2, output, 2, false);
            }
        } else if (ele->getOp() == ASTNode::PUSH) {
            functionCallFlag = true;
            std::vector<ThreeAddressNodePtr> input, output;
            while (ele->getNodeName() == "sbox_push") {
                // 将每个 PUSH 操作的左操作数添加到输入列表
                input.push_back(ele->getLhs());
                i++;
                ele = procedureH->getBlock().at(i);
            }
            // 获取 Sbox 函数标识符
            std::string sboxFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
            // 收集所有属于同一个 Sbox 函数调用的输出节点
            while (ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@")) == sboxFuncId) {
                output.push_back(ele);
                i++;
                ele = procedureH->getBlock().at(i);
            }
            i--;
            ele = procedureH->getBlock().at(i);
            for (const auto& tproc : this->procedureHs) {
                if (tproc->getName() == sboxFuncId) {
                    sboxFunctionGenModel(tproc, input, output);
                    break;
                }
            }
        } else if (ele->getOp() == ASTNode::SYMBOLINDEX) {
            ThreeAddressNodePtr left = ele->getLhs();
            //检查左操作数是否为 FFTIMES 操作 矩阵乘法
            if (left->getOp() == ASTNode::FFTIMES) {
                if (left->getLhs()->getNodeName().substr(0, 5) == "pboxm") {
                    functionCallFlag = true;
                    std::vector<ThreeAddressNodePtr> output;
                    int pboxSize = pboxM[left->getLhs()->getNodeName()].size();
                    int outputNum = (int)sqrt(pboxSize);
                    // 输出节点收集循环
                    while (outputNum > 0) {
                        // 收集所有相关的输出节点
                        output.push_back(ele);
                        i++;
                        if (i == procedureH->getBlock().size()) {
                            i--;
                            break;
                        } else {
                            ele = procedureH->getBlock().at(i);
                            left = ele->getLhs();
                            //检查每个后续节点
                            if (left != nullptr and left->getOp() == ASTNode::FFTIMES and
                                left->getLhs()->getNodeName().substr(0, 5) == "pboxm") {
                                outputNum--;
                                continue;
                            } else {//边界
                                i--;
                                left = procedureH->getBlock().at(i)->getLhs();
                                break;
                            }
                        }
                    }
                    if (outputNum == 0) i--;
                    left = procedureH->getBlock().at(i)->getLhs();
                    MatrixVectorGenModel(left->getLhs(), left->getRhs(), output);
                } else
                    assert(false);
            }
        } else if (ele->getOp() == ASTNode::TOUINT) {
            //确保了位级别信息的准确追踪和建模。
            if (ele->getLhs()->getOp() == ASTNode::BOXINDEX) {
                ThreeAddressNodePtr left = ele->getLhs();
                std::vector<int> leftIdx = extIdxFromTOUINTorBOXINDEX(left);
                // 计算转换后的类型大小（位数）
                int size = transNodeTypeSize(ele->getNodeType());
                for (int j = 0; j < size; ++j) {
                    // 为每个位创建映射
                    this->tanNameMxIndex[ele->getNodeName() + "_$B$_" + std::to_string(j)] = leftIdx[j];
                }
            }
        }
        else if (ele->getOp() == ASTNode::MOD) {
            int leftVal, rightVal; // 存储左右操作数的值
            // 情况1：从常量映射中获取值
            if (this->consTanNameMxVal.count(ele->getLhs()->getNodeName()) != 0)
                leftVal = this->consTanNameMxVal[ele->getLhs()->getNodeName()];
            // 情况2：直接从节点名称转换为整数（NULLOP表示字面常量）
            else if (ele->getLhs()->getOp() == ASTNode::NULLOP)
                leftVal = stoi(ele->getLhs()->getNodeName());
            // 其他情况：断言失败
            else
                assert(false);

            if (this->consTanNameMxVal.count(ele->getRhs()->getNodeName()) != 0)
                rightVal = this->consTanNameMxVal[ele->getRhs()->getNodeName()];
            else if (ele->getRhs()->getOp() == ASTNode::NULLOP)
                rightVal = stoi(ele->getRhs()->getNodeName());
            else
                assert(false);
            // 计算并存储模运算结果
            this->consTanNameMxVal[ele->getNodeName()] = leftVal % rightVal;
            // 将节点标记为常量
            this->constantTan.push_back(ele->getNodeName());
        } else if (ele->getOp() == ASTNode::NOT) {
            // 检查操作数是否有对应的索引
            if (this->tanNameMxIndex.count(ele->getLhs()->getNodeName()) != 0)
                // 复用操作数的索引
                this->tanNameMxIndex[ele->getNodeName()] = this->tanNameMxIndex[ele->getLhs()->getNodeName()];
            else
                assert(false);
        } else
            assert(false);
//不是函数调用
        if (!functionCallFlag) {
            //只有在左子节点是数组，并且当前节点执行的是符号索引操作时，才会进入逻辑。

            // std::cout << ele->getLhs()->getNodeType() << "  ****************  "<< ele->getOp() << "  ****************  " << ele->getNodeName() << "  **************** \n" << std::endl;
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX) {

                // 构建特殊的索引名称
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                // 在现有映射中查找并更新  将ele->getNodeName()对应的值修改为finderName对应的值
                for (const auto &pair: this->tanNameMxIndex) {
                    if (finderName == pair.first)//todo 变量命名的含义
                        this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
            //普通节点的映射处理
            else {
                //更新
                for (const auto &pair: this->tanNameMxIndex) {
                    if (ele->getLhs() != nullptr)
                        if (ele->getLhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                    if (ele->getRhs() != nullptr)
                        if (ele->getRhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
        } else// 重置标志
            functionCallFlag = false;
    }
    // 遍历所有返回值
    for (const auto& rtn : procedureH->getReturns()) {
        // 遍历现有的索引映射
        for (const auto &pair: this->tanNameMxIndex) {
            if (rtn->getNodeName() == pair.first) {//匹配
                // 存储到返回值索引映射
                this->rtnMxIndex[pair.first] = pair.second;
                // 保存返回值索引以供后续使用
                this->rtnIdxSave.push_back(pair.second);
            }
        }
    }
    // 创建输出特征向量
    std::vector<int> outputC;
    for (int & i : this->rtnIdxSave) {
        outputC.push_back(i);
    }
    // 将特征向量添加到差分特征集合
    this->differentialCharacteristic.push_back(outputC);
}


//Sbox 过程的指针  输入节点列表 输出节点列表
void TruncatedDiffSBMILP::sboxFunctionGenModel(const ProcedureHPtr &procedureH, std::vector<ThreeAddressNodePtr> input, std::vector<ThreeAddressNodePtr> output) {
    this->sboxNameMxIndex.clear();// 清空 Sbox 名称到索引的映射
    std::vector<int> inputIdx;// 创建输入索引向量

    int idx = 0;
    for (const auto & i : procedureH->getParameters().at(0)) {
//把暂时的存入sbox里面
        this->sboxNameMxIndex[i->getNodeName()] = this->tanNameMxIndex[input[idx]->getNodeName()];
        inputIdx.push_back(this->tanNameMxIndex[input[idx]->getNodeName()]);
        idx++;
    }

    std::ofstream scons(this->modelPath, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        //生成约束条件 x1 + x2 + ... + xn - A_k >= 0  xi 是输入索引，A_k 是计数器变量
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << "x" << inputIdx[i] << " + ";
            else
                scons << "x" << inputIdx[i];
        }
        scons << " - A" << ACounter << " >= 0\n";
        //生成额外的约束条件 每个输入索引 i 生成：A_k - xi >= 0
        //确保 A_k 大于或等于所有输入值
        for (auto i: inputIdx)
            scons << "A" << ACounter << " - x" << i << " >= 0\n";
        ACounter++;
    }

    bool functionCallFlag;
    //遍历处理块中的所有节点 又执行了一遍roundfunction里面的
    for (int i = 0; i < procedureH->getBlock().size(); ++i) {
        functionCallFlag = false;
        ThreeAddressNodePtr ele = procedureH->getBlock().at(i);
        if (ele->getOp() == ASTNode::XOR) {
            if (this->isConstant(ele->getLhs()) or this->isConstant(ele->getRhs())) {}
            else {
                functionCallFlag = true;
                XORGenModel(ele->getLhs(), ele->getRhs(), ele, true);
            }
        } else if (ele->getOp() == ASTNode::AND or ele->getOp() == ASTNode::OR) {
            functionCallFlag = true;
            ANDandORGenModel(ele->getLhs(), ele->getRhs(), ele, true);
        } else if (ele->getOp() == ASTNode::TOUINT) {
            if (ele->getLhs()->getOp() == ASTNode::BOXINDEX) {
                ThreeAddressNodePtr left = ele->getLhs();
                std::vector<int> leftIdx = extIdxFromTOUINTorBOXINDEX(left);
                int size = transNodeTypeSize(ele->getNodeType());
                for (int j = 0; j < size; ++j) {
                    this->sboxNameMxIndex[ele->getNodeName() + "_$B$_" + std::to_string(j)] = leftIdx[j];
                }
            }
        } else if (ele->getOp() == ASTNode::ADD) {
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
                if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                    continue;
                else {
                    i--;
                    break;
                }
            }
            ADDandMINUSGenModel(input1, input2, output, 1, true);
        } else if (ele->getOp() == ASTNode::MINUS) {
            if (ele->getLhs()->getNodeType() == NodeType::UINT or ele->getRhs()->getNodeType() == NodeType::UINT) {
                continue;
            }

            if (isConstant(ele->getLhs()) or isConstant(ele->getRhs())) {

            } else {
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
                    // todo：为什么这里op是add？
                    if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                        continue;
                    else {
                        i--;
                        break;
                    }
                }
                //todo：为什么这里issbox是false？
                ADDandMINUSGenModel(input1, input2, output, 2, false);
            }
        } else
            assert(false);
        // 处理非函数调用的情况
        if (!functionCallFlag) {
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX) {
                // 处理数组符号索引
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                for (const auto &pair: this->sboxNameMxIndex) {
                    if (finderName == pair.first)
                        this->sboxNameMxIndex[ele->getNodeName()] = pair.second;
                }
            } else {
                //处理普通操作的索引映射
                for (const auto &pair: this->sboxNameMxIndex) {
                    if (ele->getLhs() != nullptr)
                        if (ele->getLhs()->getNodeName() == pair.first)
                            this->sboxNameMxIndex[ele->getNodeName()] = pair.second;
                    if (ele->getRhs() != nullptr)
                        if (ele->getRhs()->getNodeName() == pair.first)
                            this->sboxNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
        } else
            functionCallFlag = false;
    }
    // 清空 sboxRtnIdxSave 向量 为新的返回值索引做准备
    this->sboxRtnIdxSave.clear();
    // 收集返回值的索引
    for (const auto& rtn : procedureH->getReturns()) {
        for (const auto &pair: this->sboxNameMxIndex) {
            if (rtn->getNodeName() == pair.first) {
                this->sboxRtnIdxSave.push_back(pair.second);
            }
        }
    }
    //将输出节点的名称映射到对应的返回值索引
    for (int i = 0; i < output.size(); ++i) {
        this->tanNameMxIndex[output[i]->getNodeName()] = this->sboxRtnIdxSave[i];
    }
}


//异或模型生成
//生成与 XOR 操作相关的模型，并为 XOR 操作的输入和输出生成索引，同时根据不同的条件和约束类型，调用相应的方法来处理 XOR 的约束。
void TruncatedDiffSBMILP::XORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
                             const ThreeAddressNodePtr &result, bool ifSboxFuncCall) {
//存储 left 和 right 操作数的索引值
    int inputIdx1 = 0, inputIdx2 = 0;
    //是否为sbox的区别在于，从哪个数据结构读取Index
    //找到对应的input
    if (ifSboxFuncCall) {
        for (const auto& pair : this->sboxNameMxIndex) {
            if (pair.first == left->getNodeName())
                inputIdx1 = pair.second;
            if (pair.first == right->getNodeName())
                inputIdx2 = pair.second;
        }
    } else {
        for (const auto& pair : this->tanNameMxIndex) {
            if (pair.first == left->getNodeName())
                inputIdx1 = pair.second;
            if (pair.first == right->getNodeName())
                inputIdx2 = pair.second;
        }
    }

    if (ifSboxFuncCall) {
        // 如果 left 操作数的操作符是 SYMBOLINDEX 且其左操作数的节点类型不是 UINT1（即不是 1 位无符号整数），则继续处理。
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
                //匹配后就赋值，为什么不满足后直接终止循环啊
                if (pair.first == left->getLhs()->getNodeName() + "_$B$_" + left->getRhs()->getNodeName()) {
                    inputIdx1 = pair.second;
                    this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
                }
            }
        }

        if (right->getOp() == ASTNode::SYMBOLINDEX and right->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
                if (pair.first == right->getLhs()->getNodeName() + "_$B$_" + right->getRhs()->getNodeName()) {
                    inputIdx2 = pair.second;
                    this->sboxNameMxIndex[right->getNodeName()] = inputIdx2;
                }
            }
        }
    } else {
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->tanNameMxIndex) {
                if (pair.first == left->getLhs()->getNodeName() + "_$B$_" + left->getRhs()->getNodeName()) {
                    inputIdx1 = pair.second;
                    this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
                }
            }
        }

        if (right->getOp() == ASTNode::SYMBOLINDEX and right->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->tanNameMxIndex) {
                if (pair.first == right->getLhs()->getNodeName() + "_$B$_" + right->getRhs()->getNodeName()) {
                    inputIdx2 = pair.second;
                    this->tanNameMxIndex[right->getNodeName()] = inputIdx2;
                }
            }
        }
    }


    if (ifSboxFuncCall) {
        // 如果 inputIdx1 == 0（表示 inputIdx1 还没有被初始化），则进入内部处理逻辑。
        if (inputIdx1 == 0) {
            if (!this->sboxRtnIdxSave.empty()) {
                inputIdx1 = this->sboxRtnIdxSave.front();
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
            } else {
                inputIdx1 = this->xCounter;
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
                this->xCounter++;
            }
        }
        //同理
        if (inputIdx2 == 0) {
            if (!this->sboxRtnIdxSave.empty()) {
                inputIdx2 = this->sboxRtnIdxSave.front();
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx2;
            } else {
                inputIdx2 = this->xCounter;
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx2;
                this->xCounter++;
            }
        }
    } else {
        if (inputIdx1 == 0) {
            if (!this->rtnIdxSave.empty()) {
                inputIdx1 = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
            } else {
                inputIdx1 = this->xCounter;
                this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
                this->xCounter++;
            }
        }
        if (inputIdx2 == 0) {
            if (!this->rtnIdxSave.empty()) {
                inputIdx2 = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = inputIdx2;
            } else {
                inputIdx2 = this->xCounter;
                this->tanNameMxIndex[left->getNodeName()] = inputIdx2;
                this->xCounter++;
            }
        }
    }
    // 设置输出索引
    int outputIdx = this->xCounter;
    // 根据 ifSboxFuncCall 的值来决定将 outputIdx 存储到哪个映射表中
    if (ifSboxFuncCall) {
        this->sboxNameMxIndex[result->getNodeName()] = outputIdx;
    } else {
        this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    }
    this->xCounter++;
    switch (this->xorConSel) {
        case 1:
            TruncatedDiffMILPcons::bXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
            break;
        case 2:
            TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
        case 3:
            TruncatedDiffMILPcons::bXorC3(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
            break;
        default:
            TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
    }
}


void TruncatedDiffSBMILP::ANDandORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
                                  const ThreeAddressNodePtr &result, bool ifSboxFuncCall) {
//输入索引
    int inputIdx1 = 0, inputIdx2 = 0;
    if (ifSboxFuncCall) {
        for (const auto& pair : this->sboxNameMxIndex) {
            if (pair.first == left->getNodeName())
                inputIdx1 = pair.second;
            if (pair.first == right->getNodeName())
                inputIdx2 = pair.second;
        }
    } else {
        for (const auto& pair : this->tanNameMxIndex) {
            if (pair.first == left->getNodeName())
                inputIdx1 = pair.second;
            if (pair.first == right->getNodeName())
                inputIdx2 = pair.second;
        }
    }
    // 通过判断操作符（SYMBOLINDEX、NOT 等），查找 left 和 right 节点的索引。
    // 考虑了符号索引（SYMBOLINDEX）和取反操作（NOT）
    if (ifSboxFuncCall) {
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
                if (pair.first == left->getLhs()->getNodeName() + "_$B$_" + left->getRhs()->getNodeName()) {
                    inputIdx1 = pair.second;
                    this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
                }
            }
        }//如果 left 节点的操作符是 NOT，即表示 left 是一个逻辑非操作，那么程序会查找 left->getLhs() 节点的索引，并将其赋值给 inputIdx1。
        else if (left->getOp() == ASTNode::NOT) {
            if (this->sboxNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                this->sboxNameMxIndex[left->getNodeName()] = this->sboxNameMxIndex[left->getLhs()->getNodeName()];
                inputIdx1 = this->sboxNameMxIndex[left->getNodeName()];
            } else
                assert(false);
        }

        if (right->getOp() == ASTNode::SYMBOLINDEX and right->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
                if (pair.first == right->getLhs()->getNodeName() + "_$B$_" + right->getRhs()->getNodeName()) {
                    inputIdx2 = pair.second;
                    this->sboxNameMxIndex[right->getNodeName()] = inputIdx2;
                }
            }
        } else if (right->getOp() == ASTNode::NOT) {
            if (this->sboxNameMxIndex.count(right->getLhs()->getNodeName()) != 0) {
                this->sboxNameMxIndex[right->getNodeName()] = this->sboxNameMxIndex[right->getLhs()->getNodeName()];
                inputIdx2 = this->sboxNameMxIndex[right->getNodeName()];
            } else
                assert(false);
        }
    } else {
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->tanNameMxIndex) {
                if (pair.first == left->getLhs()->getNodeName() + "_$B$_" + left->getRhs()->getNodeName()) {
                    inputIdx1 = pair.second;
                    this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
                }
            }
        } else if (left->getOp() == ASTNode::NOT) {
            if (this->tanNameMxIndex.count(left->getLhs()->getNodeName()) != 0) {
                this->tanNameMxIndex[left->getNodeName()] = this->tanNameMxIndex[left->getLhs()->getNodeName()];
                inputIdx1 = this->tanNameMxIndex[left->getNodeName()];
            } else
                assert(false);
        }

        if (right->getOp() == ASTNode::SYMBOLINDEX and right->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->tanNameMxIndex) {
                if (pair.first == right->getLhs()->getNodeName() + "_$B$_" + right->getRhs()->getNodeName()) {
                    inputIdx2 = pair.second;
                    this->tanNameMxIndex[right->getNodeName()] = inputIdx2;
                }
            }
        } else if (right->getOp() == ASTNode::NOT) {
            if (this->tanNameMxIndex.count(right->getLhs()->getNodeName()) != 0) {
                this->tanNameMxIndex[right->getNodeName()] = this->tanNameMxIndex[right->getLhs()->getNodeName()];
                inputIdx2 = this->tanNameMxIndex[right->getNodeName()];
            } else
                assert(false);
        }
    }
    // 索引的重用和 新索引的分配
    if (ifSboxFuncCall) {
        if (inputIdx1 == 0) {
            // 如果sboxRtnIdxSave不为空，从其中获取一个saved索引
            if (!this->sboxRtnIdxSave.empty()) {
                inputIdx1 = this->sboxRtnIdxSave.front();
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
            } else {
                // 使用xCounter作为新索引并递增
                inputIdx1 = this->xCounter;
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
                this->xCounter++;
            }
        }
        if (inputIdx2 == 0) {
            if (!this->sboxRtnIdxSave.empty()) {
                inputIdx2 = this->sboxRtnIdxSave.front();
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx2;
            } else {
                inputIdx2 = this->xCounter;
                this->sboxNameMxIndex[left->getNodeName()] = inputIdx2;
                this->xCounter++;
            }
        }
    } else {
        if (inputIdx1 == 0) {
            if (!this->rtnIdxSave.empty()) {
                inputIdx1 = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
            } else {
                inputIdx1 = this->xCounter;
                this->tanNameMxIndex[left->getNodeName()] = inputIdx1;
                this->xCounter++;
            }
        }
        if (inputIdx2 == 0) {
            if (!this->rtnIdxSave.empty()) {
                inputIdx2 = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = inputIdx2;
            } else {
                inputIdx2 = this->xCounter;
                this->tanNameMxIndex[left->getNodeName()] = inputIdx2;
                this->xCounter++;
            }
        }
    }

    int outputIdx = this->xCounter;
    // 记录输出节点名与索引的映射
    this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    this->xCounter++;// 索引计数器递增
    if (mode == "AS")// Active S-box 生成用于计算活跃S盒数量的约束
        TruncatedDiffMILPcons::bAndOrC(this->modelPath, inputIdx1, inputIdx2, outputIdx);
    else if (mode == "DC")//Differential Characteristic 生成用于跟踪差分特征的约束
        TruncatedDiffMILPcons::dAndOrC(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->PCounter);
    else
        assert(false);
}


void TruncatedDiffSBMILP::SboxGenModel(const ThreeAddressNodePtr &sbox, const ThreeAddressNodePtr &input,
                              const ThreeAddressNodePtr &output) {
    // 从输入节点提取索引值 是block里面的索引
    std::vector<int> inputIdx = extIdxFromTOUINTorBOXINDEX(input);
    int outputSize = sboxOutputSize[sbox->getNodeName()];
    std::vector<int> outputIdx;//这里也是block的索引
    // 为每个输出位分配索引
    for (int i = 0; i < outputSize; ++i) {
        outputIdx.push_back(this->xCounter);
        this->tanNameMxIndex[output->getNodeName() + "_$B$_" + std::to_string(i)] = this->xCounter;
        this->xCounter++;
    }

    if (this->mode == "AS") {
        switch (this->sboxConSel) {//这些值都是预定义的默认的
            case 1://基本约束+分支数最小值约束
                TruncatedDiffMILPcons::bSboxC1(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->branchNumMin[sbox->getNodeName()], this->dCounter, this->ACounter, sboxIfInjective[sbox->getNodeName()]);
                break;
            case 2://考虑单射性质的约束
                TruncatedDiffMILPcons::bSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter, sboxIfInjective[sbox->getNodeName()]);
                break;
            case 3://基本线性约束
                TruncatedDiffMILPcons::bSboxC3(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter);
                break;
            default:
                TruncatedDiffMILPcons::bSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter, sboxIfInjective[sbox->getNodeName()]);
        }
    } else if (this->mode == "DC") {//比AS模式多考虑：PCounter: 概率相关计数器   sboxExtWeighted.size(): 扩展权重信息
        switch (this->sboxConSel) {
            case 1://包含概率计算的完整约束  C1最精确但复杂度高
                TruncatedDiffMILPcons::dSboxC1(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->branchNumMin[sbox->getNodeName()], this->dCounter, this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
                break;
            case 2://考虑单射的差分约束 C2在精确度和效率间取平衡
                TruncatedDiffMILPcons::dSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
                break;
            case 3://基本差分约束 C3最简单但可能不够精确
                TruncatedDiffMILPcons::dSboxC3(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, this->sboxExtWeighted.size());
                break;
            default:
                TruncatedDiffMILPcons::dSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
        }
    } else
        assert(false);
}

void TruncatedDiffSBMILP::PboxGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
                              const ThreeAddressNodePtr &output) {
    // 从Box映射表中获取该P盒的置换规则
    std::vector<int> pboxValue = this->Box[pbox->getNodeName()];
    std::vector<int> inputIdx = extIdxFromTOUINTorBOXINDEX(input);
    // 创建输出索引向量， 初始化大小与P盒置换表相同
    std::vector<int> outputIdx;
    for (int i = 0; i < pboxValue.size(); ++i)
        outputIdx.push_back(0);
    //置换后重排索引
    for (int i = 0; i < pboxValue.size(); ++i)
        outputIdx[i] = inputIdx[pboxValue[i]];
    //记录映射关系
    for (int i = 0; i < outputIdx.size(); ++i)
        this->tanNameMxIndex[output->getNodeName() + "_$B$_" + std::to_string(i)] = outputIdx[i];
}


void TruncatedDiffSBMILP::MatrixVectorGenModel(const ThreeAddressNodePtr &pboxm, const ThreeAddressNodePtr &input,
                                      const vector<ThreeAddressNodePtr> &output) {
    std::vector<ThreeAddressNodePtr> inputTAN;
    if (input->getOp() == ASTNode::BOXINDEX) {
        ThreeAddressNodePtr left = input;
        // 循环处理嵌套的 BOXINDEX 操作
        while (left->getOp() == ASTNode::BOXINDEX) {
            inputTAN.push_back(left->getLhs());
            left = left->getRhs();
        }
        inputTAN.push_back(left);
    } else
        assert(false);

    std::vector<std::vector<int>> Matrix;
    std::vector<int> pboxmValue = pboxM[pboxm->getNodeName()];
    int rowSize = inputTAN.size(), rowCounter = 0;
    std::vector<int> tempRow;
    //构建置换盒矩阵 一行一行构建
    for (int & i : pboxmValue) {
        tempRow.push_back(i);
        rowCounter++;
        if (rowCounter == rowSize) {
            Matrix.push_back(tempRow);
            tempRow.clear();
            rowCounter = 0;
        }
    }
    // 有限域矩阵构建
    tempRow.clear();
    rowCounter = 0;
    std::vector<int> ffmValue = Ffm[pboxm->getNodeName()];
    std::vector<std::vector<int>> Ffm;
    int ffmRowSize = int(sqrt(ffmValue.size()));
    for (int & i : ffmValue) {
        tempRow.push_back(i);
        rowCounter++;
        if (rowCounter == ffmRowSize) {
            Ffm.push_back(tempRow);
            tempRow.clear();
            rowCounter = 0;
        }
    }

    //输入节点类型决定位宽
    int eleSize;
    if (inputTAN[0]->getNodeType() == NodeType::PARAMETER)
        eleSize = 1;
    else
        eleSize = transNodeTypeSize(inputTAN[0]->getNodeType());

    if (eleSize != 1) {
        // 2.1 矩阵字符串表示构建
        std::vector<std::vector<std::string>> MatrixStr;
        for (const auto& row : Matrix) {
            std::vector<std::string> tt;
            for (auto ele: row) {
                // 十进制 转换为 二进制字符串并填充前导零
                std::string eleB = std::to_string(utilities::d_to_b(ele));
                for (int i = eleB.size(); i < eleSize; ++i)
                    eleB = "0" + eleB;
                tt.push_back(eleB);
            }
            MatrixStr.push_back(tt);
        }
        // 2.2 模数处理
        int module = Ffm[2][int(pow(2, (eleSize - 1)))];
        std::string moduleStr = std::to_string(utilities::d_to_b(module));
        for (int i = moduleStr.size(); i < eleSize; ++i)
            moduleStr = "0" + moduleStr;
        // 构建模数向量
        std::vector<int> moduleVec;
        for (char i : moduleStr) {
            if (i == '0') moduleVec.push_back(0);
            else if (i == '1') moduleVec.push_back(1);
        }
        // 3.1 输出映射构建
        std::map<ThreeAddressNodePtr, std::vector<ThreeAddressNodePtr>> MoutMap;
        std::map<ThreeAddressNodePtr, std::vector<std::string>> MoutMapMatrix;
        // 为每个输出建立输入映射和矩阵映射
        for (int i = 0; i < output.size(); ++i) {
            std::vector<ThreeAddressNodePtr> MoutEleMap;
            std::vector<std::string> MoutEleMapMatrix;
            for (int j = 0; j < rowSize; ++j) {
                MoutEleMap.push_back(inputTAN[j]);
                MoutEleMapMatrix.push_back(MatrixStr[i][j]);
            }
            MoutMap[output[i]] = MoutEleMap;
            MoutMapMatrix[output[i]] = MoutEleMapMatrix;
        }
        // 3.2 索引映射构建
        std::map<ThreeAddressNodePtr, std::vector<int>> MoutIdxMap;
        std::map<ThreeAddressNodePtr, std::vector<int>> MintIdxMap;
        // 构建输入和输出索引映射
        for (auto ele : inputTAN) {
            std::vector<int> inputIdx = extIdxFromTOUINTorBOXINDEX(ele);
            MintIdxMap[ele] = inputIdx;
        }
        for (auto ele : output) {
            std::vector<int> outputIdx;
            for (int i = 0; i < eleSize; ++i) {
                this->tanNameMxIndex[ele->getNodeName() + "_$B$_" + std::to_string(i)] = this->xCounter;
                outputIdx.push_back(this->xCounter);
                this->xCounter++;
            }
            MoutIdxMap[ele] = outputIdx;
        }
        // 构建输出索引到输入索引的映射和溢出索引
        std::map<std::vector<int>, std::vector<std::vector<int>>> MoutIdxIntIdxes;
        std::map<std::vector<int>, std::vector<int>> MoutIdxOverflowIdxes;

        auto item = MoutMap.begin();            // 输出到输入节点的映射迭代器
        auto itemMoutMatrix = MoutMapMatrix.begin();  // 输出到矩阵元素的映射迭代器
        for (int i = 0; i < MoutMap.size(); ++i) {
            std::vector<std::vector<int>> tMapIdxes;  // 存储映射的索引
            std::vector<int> tOverflows;              // 存储溢出的位
            for (int j = 0; j < itemMoutMatrix->second.size(); ++j) {
                // 获取输入索引和矩阵元素
                std::vector<int> x_i = MintIdxMap[item->second[j]];  // 获取输入索引
                std::string M_ij = itemMoutMatrix->second[j];
                int shiftNum = 0;
                // 处理移位和溢出
                for (int k = 0; k < eleSize; ++k) {
                    // 从最低位开始处理每一位
                    if (M_ij[eleSize - 1 - k] == '1') {// 如果当前位为1
                        if (k > 0) {  // 需要位移
                            // 处理溢出位
                            for (int l = 0; l < k; ++l) {
                                auto finder = std::find(tOverflows.begin(), tOverflows.end(), x_i[l]);
                                if (finder != tOverflows.end())
                                    tOverflows.erase(finder);    // 如果已存在则移除
                                else
                                    tOverflows.push_back(x_i[l]); // 否则添加为溢出位
                            }
                            tMapIdxes.push_back(shiftVec(x_i, k)); // 添加位移后的向量
                        } else {
                            tMapIdxes.push_back(x_i);  // 不需要位移，直接添加
                        }
                    } else if (M_ij[eleSize - 1 - k] == '0')
                        continue;
                    shiftNum++;
                }
            }
            // 存储处理结果
            MoutIdxIntIdxes[MoutIdxMap[item->first]] = tMapIdxes;
            MoutIdxOverflowIdxes[MoutIdxMap[item->first]] = tOverflows;
            item++;
            itemMoutMatrix++;
        }

        auto itemMidx = MoutIdxIntIdxes.begin();
        auto itemMove = MoutIdxOverflowIdxes.begin();
        // 根据matrixConSel生成不同类型的约束
        for (int i = 0; i < MoutIdxIntIdxes.size(); ++i) {
            if (matrixConSel == 1 or matrixConSel == 2) {
                TruncatedDiffMILPcons::bMatrixEntryC12(this->modelPath, itemMidx->second, itemMidx->first, itemMove->second, moduleVec,
                                              this->xCounter, this->yCounter, this->fCounter, this->dCounter, this->matrixConSel);
            } else if (matrixConSel == 2) {
                TruncatedDiffMILPcons::bMatrixEntryC3(this->modelPath, itemMidx->second, itemMidx->first, itemMove->second, moduleVec,
                                             this->xCounter, this->yCounter, this->fCounter);
            }
            itemMidx++;
            itemMove++;
        }
    }
    // 元素大小等于1
    else {
        // 构建简单的输出到输入映射
        std::map<ThreeAddressNodePtr, std::vector<ThreeAddressNodePtr>> MoutMap;
        for (int i = 0; i < output.size(); ++i) {
            std::vector<ThreeAddressNodePtr> MoutEleMap;
            for (int j = 0; j < rowSize; ++j) {
                if (Ffm[Matrix[i][j]][1] == 1) {
                    MoutEleMap.push_back(inputTAN[j]);
                }
            }
            MoutMap[output[i]] = MoutEleMap;
        }

        for (auto pair : MoutMap) {
            if (pair.second.size() >= 2) {
                if (this->matrixConSel == 1 or this->matrixConSel == 2) {
                    multiXORGenModel12(pair.second, pair.first);
                } else if (this->matrixConSel == 3) {
                    multiXORGenModel3(pair.second, pair.first);
                }
            }
            else {// 直接映射单个输入到输出
                int rrr = this->tanNameMxIndex[pair.second.at(0)->getNodeName()];
                this->tanNameMxIndex[pair.first->getNodeName()] = this->tanNameMxIndex[pair.second.at(0)->getNodeName()];
            }
        }
    }
}

//生成多输入XOR操作的差分分析约束模型
void TruncatedDiffSBMILP::multiXORGenModel12(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result) {
    // 获取前两个输入节点
    ThreeAddressNodePtr input1 = input[0], input2 = input[1];
    int inputIdx1 = 0, inputIdx2 = 0;
    // 查找输入节点的索引
    for (const auto& pair : this->tanNameMxIndex) {
        if (pair.first == input1->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == input2->getNodeName())
            inputIdx2 = pair.second;
    }
    // 为第一个输入分配索引
    if (inputIdx1 == 0) {
        if (!this->rtnIdxSave.empty()) {
            inputIdx1 = this->rtnIdxSave.front();
            this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            this->tanNameMxIndex[input1->getNodeName()] = inputIdx1;
        } else {
            inputIdx1 = this->xCounter;
            this->tanNameMxIndex[input1->getNodeName()] = inputIdx1;
            this->xCounter++;
        }
    }
    if (inputIdx2 == 0) {
        if (!this->rtnIdxSave.empty()) {
            inputIdx2 = this->rtnIdxSave.front();
            rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            this->tanNameMxIndex[input2->getNodeName()] = inputIdx2;
        } else {
            inputIdx2 = this->xCounter;
            this->tanNameMxIndex[input2->getNodeName()] = inputIdx2;
            this->xCounter++;
        }
    }

    int outputIdx = this->xCounter;
    this->xCounter++;
    if (input.size() == 2)
        this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    // 根据matrixConSel选择不同的约束模型
    switch (matrixConSel) {
        case 1://包含概率权重（dCounter）
            TruncatedDiffMILPcons::bXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
            break;
        case 2://不考虑概率权重
            TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
        default:
            TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
    }
//如果输入大于两个
    if (input.size() > 2) {
        for (int i = 2; i < input.size(); ++i) {
            // 使用前一个XOR的输出作为新的输入1
            inputIdx1 = outputIdx;
            ThreeAddressNodePtr inputNew = input[i];
            for (const auto& pair : this->tanNameMxIndex)
                if (pair.first == inputNew->getNodeName())
                    inputIdx2 = pair.second;

            if (inputIdx2 == 0) {
                if (!this->rtnIdxSave.empty()) {
                    inputIdx2 = this->rtnIdxSave.front();
                    this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                    this->tanNameMxIndex[inputNew->getNodeName()] = inputIdx2;
                } else {
                    inputIdx2 = this->xCounter;
                    this->tanNameMxIndex[inputNew->getNodeName()] = inputIdx2;
                    this->xCounter++;
                }
            }

            outputIdx = this->xCounter;
            this->xCounter++;
            if (i == input.size() - 1)
                this->tanNameMxIndex[result->getNodeName()] = outputIdx;
            switch (matrixConSel) {
                case 1:
                    TruncatedDiffMILPcons::bXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
                    break;
                case 2:
                    TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
                    break;
                default:
                    TruncatedDiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            }
        }
    }
}

//直接处理多输入XOR，一次性生成约束
// 先收集所有输入索引，然后一次性生成约束
void TruncatedDiffSBMILP::multiXORGenModel3(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result) {
//收集输入索引
    std::vector<int> inputIdx;
    for (auto ele : input) {
        bool finder = false;
        // 在现有映射中查找索引
        for (const auto& pair : this->tanNameMxIndex) {
            if (pair.first == ele->getNodeName()) {
                inputIdx.push_back(pair.second);
                finder = true;
            }
        }
        // 如果没找到，暂时用0标记
        if (!finder) {
            inputIdx.push_back(0);
        }
    }

    for (int i = 0; i < inputIdx.size(); ++i) {
        if (inputIdx[i] == 0) {// 对于之前标记为0的索引
            if (!this->rtnIdxSave.empty()) {
                // 优先使用保存的返回值索引
                inputIdx[i] = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[input[i]->getNodeName()] = inputIdx[i];
            } else {
                // 否则分配新索引
                inputIdx[i] = this->xCounter;
                this->tanNameMxIndex[input[i]->getNodeName()] = inputIdx[i];
                this->xCounter++;
            }
        }
    }

    int outputIdx = this->xCounter;
    this->xCounter++;
    this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    TruncatedDiffMILPcons::bNXorC3(this->modelPath, inputIdx, outputIdx, this->yCounter);
}

//1加法 2减法
void TruncatedDiffSBMILP::ADDandMINUSGenModel(vector<ThreeAddressNodePtr> &input1, vector<ThreeAddressNodePtr> &input2,
                                     const vector<ThreeAddressNodePtr> &output, int AddOrMinus, bool ifSboxFuncCall) {
    std::vector<int> inputIdx1, inputIdx2; // 存储输入索引
    std::vector<std::vector<ThreeAddressNodePtr>> input = {input1, input2};
    if (ifSboxFuncCall) {
        for (auto in: input1) {
            // 情况1：如果节点名已存在于sboxNameMxIndex中
            if (this->sboxNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx1.push_back(this->sboxNameMxIndex.find(in->getNodeName())->second);
            }
            // 情况2：如果有可重用的索引
            else if (!this->sboxRtnIdxSave.empty()) {
                this->sboxNameMxIndex[in->getNodeName()] = this->sboxRtnIdxSave.front();
                inputIdx1.push_back(this->sboxRtnIdxSave.front());
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
            }
            // 情况3：分配新索引
            else {
                this->sboxNameMxIndex[in->getNodeName()] = this->xCounter;
                inputIdx1.push_back(this->xCounter);
                this->xCounter++;
            }
        }
    } else {
        for (auto in: input1) {
            if (this->tanNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx1.push_back(this->tanNameMxIndex.find(in->getNodeName())->second);
            }
            //rtnIdxSave存储了之前使用过、现在可以重用的索引
            else if (!this->rtnIdxSave.empty()) {
                // 获取并记录重用的索引
                this->tanNameMxIndex[in->getNodeName()] = this->rtnIdxSave.front();
                // 存储节点名到索引的映射关系

                // 将重用的索引添加到输入索引列表
                inputIdx1.push_back(this->rtnIdxSave.front());

                // 移除已使用的索引
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            } else {
                this->tanNameMxIndex[in->getNodeName()] = this->xCounter;
                inputIdx1.push_back(this->xCounter);
                this->xCounter++;
            }
        }
    }

    if (ifSboxFuncCall) {
        for (auto in: input2) {
            if (this->sboxNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx2.push_back(this->sboxNameMxIndex.find(in->getNodeName())->second);
            } else if (!this->sboxRtnIdxSave.empty()) {
                this->sboxNameMxIndex[in->getNodeName()] = this->sboxRtnIdxSave.front();
                inputIdx2.push_back(this->sboxRtnIdxSave.front());
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
            } else {
                this->sboxNameMxIndex[in->getNodeName()] = this->xCounter;
                inputIdx2.push_back(this->xCounter);
                this->xCounter++;
            }
        }
    } else {
        for (auto in: input2) {
            if (this->tanNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx2.push_back(this->tanNameMxIndex.find(in->getNodeName())->second);
            } else if (!this->rtnIdxSave.empty()) {
                this->tanNameMxIndex[in->getNodeName()] = this->rtnIdxSave.front();
                inputIdx2.push_back(this->rtnIdxSave.front());
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
            } else {
                this->tanNameMxIndex[in->getNodeName()] = this->xCounter;
                inputIdx2.push_back(this->xCounter);
                this->xCounter++;
            }
        }
    }

    std::vector<int> outputIdx;
    if (ifSboxFuncCall) {
        for (const auto& ele : output) {
            this->sboxNameMxIndex[ele->getNodeName()] = this->xCounter;
            outputIdx.push_back(this->xCounter);
            this->xCounter++;
        }
    } else {
        for (const auto& ele : output) {
            this->tanNameMxIndex[ele->getNodeName()] = this->xCounter;
            outputIdx.push_back(this->xCounter);
            this->xCounter++;
        }
    }

    if (this->mode == "AS") {
        if (AddOrMinus == 1)
            TruncatedDiffMILPcons::bAddC(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->ARXineqs, dCounter, PCounter);
        else if (AddOrMinus == 2)//重排参数a = c - b 重排为 c - b = a
            TruncatedDiffMILPcons::bAddC(this->modelPath, outputIdx, inputIdx2, inputIdx1, this->ARXineqs, dCounter, PCounter);
        else
            assert(false);
    } else if (this->mode == "DC") {
        if (AddOrMinus == 1)
            TruncatedDiffMILPcons::dAddC(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->ARXineqs, dCounter, PCounter);
        else if (AddOrMinus == 2)
            TruncatedDiffMILPcons::dAddC(this->modelPath, outputIdx, inputIdx2, inputIdx1, this->ARXineqs, dCounter, PCounter);
        else
            assert(false);
    } else
        assert(false);
}
