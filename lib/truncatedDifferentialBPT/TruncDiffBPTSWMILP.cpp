//
// Created by Septi on 6/6/2023.
//

#include "truncatedDifferentialBPT/TruncDiffBPTSWMILP.h"

extern std::map<std::string, std::vector<int>> allBox;
extern map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;


TruncDiffBPTSWMILP::TruncDiffBPTSWMILP(const vector<ProcedureHPtr> &procedureHs, std::string target,int redMode)
        : procedureHs(procedureHs), target(move(target)), redMode(redMode)  {
    this->Box = allBox;
    this->cipherName = ::cipherName;
}

void TruncDiffBPTSWMILP::MGR() {
    preprocess(pboxM, Ffm);//这里的ffm是全局变量

    this->finalResults.clear();
    this->finalClockTime.clear();
    this->finalTimeTime.clear();

    this->pathPrefix += target + "/";
    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix;
    this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix;
    this->diffCharacteristicPath = this->pathPrefix + "truncBPTdifferentialCharacteristics/" + this->pathSuffix;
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
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_model.lp";
        this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_results.txt";
        system(("touch " + this->modelPath).c_str());
        system(("touch " + this->resultsPath).c_str());
        this->diffCharacteristicPath = this->pathPrefix + "truncBPTdifferentialCharacteristics/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_differential_characteristic.txt";
        system(("touch " + this->diffCharacteristicPath).c_str());

        system(("rm " + this->modelPath).c_str());
        if (this->target == "truncBPTcryptanalysis")
            cryptanalysis();
        else if (this->target == "evaluation")
            evaluation();
        else
            assert(false);

        vector<double> finalTotalRoundClockTime;
        vector<double> finalTotalRoundTimeTime;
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

        this->tanNameMxIndex.clear();
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();
        this->dCounter = 1;
        this->ACounter = 1;
        this->PCounter = 1;
        this->xorPCounter=1;
        this->differentialCharacteristic.clear();
        this->roundSboxIndexSave.clear();
        this->roundPcounterIndexSave.clear();
        this->roundPboxMIndexSave.clear();
        this->sboxFindFlag = false;
        this->sboxIndexSave.clear();
        std::ofstream fResults(this->finalResultsPath, std::ios::trunc);
        if (!fResults){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            if (this->target == "truncBPTcryptanalysis") {
                fResults << " ***************** FINAL RESULTS ***************** \n\n";
                for (int j = 0; j < finalResults.size(); ++j) {
                    fResults << "Results Of " << j + 1 << " Rounds : \n";
                    fResults << "\tObj : " << finalResults[j] << "\n";
                    fResults << "\tclockTime : " << finalClockTime[j] << "\n";
                    fResults << "\ttimeTime : " << finalTimeTime[j] << "\n\n";
                }
                fResults << " ***************** FINAL RESULTS ***************** \n";
            } else if (this->target == "evaluation") {
                fResults << "-------------------------- FINAL RESULTS -------------------------- \n\n";
                for (int j = 0; j <= this->finalResults.size(); ++j) {
                    if (j == this->securityRoundNumBound - 1) {
                        fResults << "\n****************************************************************\n";
                        fResults << "the block cipher is security enough when the round number is : " << j + 1 << "\n";
                        fResults << "****************************************************************\n\n\n\n";

                        fResults << "***************** Results Of " << j + 1 << " Rounds *****************\n";
                        // fResults << "\tnumber of active sboxes for security bounding : " << this->finalResults[j] << "\n";
                        fResults << "\tnumber of target active sboxes for security bounding : " << this->targetNdiff << "\n";
                        fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                        fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                        // 加上不可解模型求解时间的所有时间
                        fResults << "\ttotalRoundClockTime : " << finalTotalRoundClockTime[j] << "\n";
                        fResults << "\ttotalRoundTimeTime : " << finalTotalRoundTimeTime[j] << "\n\n\n";
                    } else {
                        fResults << "***************** Results Of " << j + 1 << " Rounds *****************\n";
                        fResults << "\tnumber of active sboxes : " << this->finalResults[j] << "\n";
                        fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                        fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                        // 加上不可解模型求解时间的所有时间
                        fResults << "\ttotalRoundClockTime : " << finalTotalRoundClockTime[j] << "\n";
                        fResults << "\ttotalRoundTimeTime : " << finalTotalRoundTimeTime[j] << "\n\n\n";
                    }
                }
                fResults << " -------------------------- FINAL RESULTS -------------------------- \n";
            }
            fResults.close();
        }
    }
    if (target == "truncBPTcryptanalysis") {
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
                std::cout << "\tnumber of target active sboxes for security bounding : " << this->targetNdiff << "\n";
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


void TruncDiffBPTSWMILP::cryptanalysis() {
    programGenModel();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model,line;
    while (getline(file, line)) {model += line + "\n";}
    file.close();

    if (model != "") {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            target << "Minimize\n";
            // for (int i = 0; i < sboxIndexSave.size(); ++i) {
            //     target << "A" << sboxIndexSave[i];
            //     if (i != sboxIndexSave.size() - 1) {
            //         target << " + ";
            //     }
            // }
            if (!this->BPTExtWeighted.empty()) {
                // 使用带权重的S盒
                for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
                    int k = 0;
                    for (auto weight: this->BPTExtWeighted) {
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
            //如果有xor的概率存在的话，就加上xor的概率
            if (this->xorPCounter>1)
            {
                target << " + " ;
                for (int i = 1; i < this->xorPCounter; i ++) {
                    target << "xorP" << i;
                    if (i != this->xorPCounter - 1) target << " + ";
                }
            }
            target << "\n" << "Subject To\n";
//添加对PT的额外约束
            //10轮太慢了，这里尝试限定
            // for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
            //     int k = 0;
            //     for (auto weight: this->BPTExtWeighted) {
            //         if (weight != 1)
            //             target << weight << " P" << i + k;
            //         else
            //             target << "P" << i + k;
            //         if (i + k != this->PCounter - 1) target << " + ";
            //         else target <<  " <= 10\n";
            //         k++;
            //     }
            // }
            // for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
            //     int k = 0;
            //     for (auto weight: this->BPTExtWeighted) {
            //         if (weight != 1)
            //             target << weight << " P" << i + k;
            //         else
            //             target << "P" << i + k;
            //         if (i + k != this->PCounter - 1) target << " + ";
            //         else target <<  " >= 0\n";
            //         k++;
            //     }
            // }

            //约束第一轮的轮函数的输入不为0，而不是所有的输入
            for (int i = 0; i < this->blockSize; ++i) {
                if (i != this->blockSize - 1)
                    target << "A" << std::to_string(i + 1) << " + ";
                else
                    target << "A" << std::to_string(i + 1);
            }
            target << " >= 1\n";

            //todo：CLEFIA尝试约束只有一个固定的为1
            // target << "A5 = 1\n";
            // for (int i = 1; i <= this->blockSize; ++i) {
            //     if (i != 5 )
            //         target << "A" << std::to_string(i) << " = 0\n ";
            //     // else
            //     //     target << "A" << std::to_string(i + 1);
            // }
            // // target << " = 0\n";
            // // target << "A2 = 0\nA3 = 0\nA4 = 0\n";


            // 不能直接约束sbox的输入不全为0，比如Piccolo他的轮函数是SPS结构，就不对了啊
            // for (int i = 0; i < this->roundSboxIndexSave[0].size(); ++i) {
            //     if (i != this->roundSboxIndexSave[0].size() - 1)
            //         target << "A" << this->roundSboxIndexSave[0][i]+1 << " + ";
            //     else
            //         target << "A" << this->roundSboxIndexSave[0][i]+1;
            // }
            // target << " >= 1\n";

            // if (this->speedup1) {
            //     for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
            //         for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
            //             if (k != this->differentialCharacteristic[j].size() - 1)
            //                 target << "A" << std::to_string(this->differentialCharacteristic[j][k]) << " + ";
            //             else
            //                 target << "A" << std::to_string(this->differentialCharacteristic[j][k]);
            //         }
            //         if (this->differentialCharacteristic[j].size() > 0) target << " >= 1\n";
            //     }
            // } else {
            //     for (int i = 0; i < this->blockSize; ++i) {
            //         if (i != this->blockSize - 1)
            //             target << "A" << std::to_string(i + 1) << " + ";
            //         else
            //             target << "A" << std::to_string(i + 1);
            //     }
            //     target << " >= 1\n";
            // }
            //
            // if (this->speedup2) {
            //
            //     for (int i = 0; i < this->roundSboxIndexSave.size(); ++i) {
            //         for (int j = this->roundSboxIndexSave.size() - i - 1; j < this->roundSboxIndexSave.size(); ++j) {
            //             for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
            //                 target << "A" << this->roundSboxIndexSave[j][k];
            //                 if (k != this->roundSboxIndexSave[j].size() - 1) target << " + ";
            //             }
            //             if (j != this->roundSboxIndexSave.size() - 1) target << " + ";
            //         }
            //         target << " - " << this->finalResults[i] << " >= 0\n";
            //     }
            //
            //     for (int i = 0; i < this->roundSboxIndexSave.size(); ++i) {
            //         for (int j = 0; j < i + 1; ++j) {
            //             for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
            //                 target << "A" << this->roundSboxIndexSave[j][k];
            //                 if (k != this->roundSboxIndexSave[j].size() - 1) target << " + ";
            //             }
            //             if (j != i) target << " + ";
            //         }
            //         target << " - " << this->finalResults[i] << " >= 0\n";
            //     }
            // }

            target << model;
            target.close();
        }
    }
    std::ofstream binary(this->modelPath, std::ios::app);
    if (!binary){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        binary << "Binary\n";
        for (int i = 1; i < this->dCounter; ++i)
            binary << "d" << i << "\n";
        for (int i = 1; i < this->ACounter; ++i)
            binary << "A" << i << "\n";
        for (int i = 1; i < this->PCounter; ++i)
            binary << "P" << i << "\n";
        for (int i = 1; i < this->xorPCounter; ++i)
            binary << "xorP" << i << "\n";
        binary << "End";
        binary.close();
    }
}


void TruncDiffBPTSWMILP::evaluation() {
    if (this->evaluationSize == 0)
        this->evaluationSize = this->blockSize;
    this->targetNdiff = int(ceil(this->currentRound * ((this->evaluationSize / this->sboxMDP) / this->totalRoundNum))) - 1;

    programGenModel();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model,line;
    while (getline(file, line)) {model += line + "\n";}
    file.close();

    if (model != "") {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            target << "Subject To\n";
            for (int i = 0; i < sboxIndexSave.size(); ++i) {
                target << "A" << sboxIndexSave[i];
                if (i != sboxIndexSave.size() - 1) {
                    target << " + ";
                }
            }
            target << " <= " << this->targetNdiff << "\n";

            if (this->speedup1) {
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << "A" << std::to_string(this->differentialCharacteristic[j][k]) << " + ";
                        else
                            target << "A" << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    if (this->differentialCharacteristic[j].size() > 0) target << " >= 1\n";
                }
            } else {
                for (int i = 0; i < this->blockSize; ++i) {
                    if (i != this->blockSize - 1)
                        target << "A" << std::to_string(i + 1) << " + ";
                    else
                        target << "A" << std::to_string(i + 1);
                }
                target << " >= 1\n";
            }

            if (this->speedup2) {
                for (int i = 0; i < this->finalResults.size(); ++i) {
                    for (int j = this->currentRound - i - 1; j < this->currentRound; ++j) {
                        for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
                            target << "A" << this->roundSboxIndexSave[j][k];
                            if (k != this->roundSboxIndexSave[j].size() - 1) target << " + ";
                        }
                        if (j != this->currentRound - 1) target << " + ";
                    }
                    target << " - " << this->finalResults[i] << " >= 0\n";
                }

                for (int i = 0; i < this->finalResults.size(); ++i) {
                    for (int j = 0; j < i + 1; ++j) {
                        for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k) {
                            target << "A" << this->roundSboxIndexSave[j][k];
                            if (k != this->roundSboxIndexSave[j].size() - 1) target << " + ";
                        }
                        if (j != i) target << " + ";
                    }
                    target << " - " << this->finalResults[i] << " >= 0\n";
                }
            }

            target << model;
            target.close();
        }
    }
    std::ofstream binary(this->modelPath, std::ios::app);
    if (!binary){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        binary << "Binary\n";
        for (int i = 1; i < dCounter; ++i)
            binary << "d" << i << "\n";
        for (int i = 1; i < ACounter; ++i)
            binary << "A" << i << "\n";
        binary << "End";
        binary.close();
    }
}


void TruncDiffBPTSWMILP::solver() {
    clock_t startTime, endTime;
    startTime = clock();
    time_t star_time = 0, end_time;
    star_time = time(NULL);
    GRBEnv env = GRBEnv(true);
    env.start();

    env.set(GRB_IntParam_Threads, this->gurobiThreads);
    env.set(GRB_IntParam_MIPFocus, 3);
    env.start();
    GRBModel model = GRBModel(env, modelPath);
    model.set(GRB_IntParam_MIPFocus, 2);
    model.set(GRB_DoubleParam_TimeLimit, this->gurobiTimer);
    model.optimize();
    endTime = clock();
    end_time = time(NULL);

    int optimstatus = model.get(GRB_IntAttr_Status);
    int result = 0;
    double clockTime = (double)(endTime - startTime) / CLOCKS_PER_SEC;
    double timeTime = difftime( end_time, star_time);

    if (this->target == "truncBPTcryptanalysis") {
        if (optimstatus == 2) {
            result = model.get(GRB_DoubleAttr_ObjVal);

            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << result << "\n";
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";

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
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j) {
                    // if (j%2 == 0)
                    //     dcs << j/2 << "-th input difference\n";
                    // else
                    //     dcs << (j-1)/2 << "-th output difference\n";
                    if (j == 0)
                        dcs << "input difference\n";
                    else if (j>0&&j<this->differentialCharacteristic.size()-1)
                        dcs << j << "-th difference\n";
                    else
                        dcs << "out difference\n";
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        dcs << dcVarMaps["A" + std::to_string(this->differentialCharacteristic[j][k])];
                        if ((k+1)%8 == 0)
                            dcs << " ";
                        if (k == this->differentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
                dcs << "\n PCounter\n";
                //把概率pcounter输出来看看

                int currPcounterSize=this->roundPcounterIndexSave[0].size();
                if (!this->BPTExtWeighted.empty()) {
                    // 使用带权重的
                    // for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
                    //     int k = 0;
                    //     if ((i-1)%currPcounterSize==0) dcs<<"\n";
                    //     for (auto weight: this->BPTExtWeighted) {
                    //         int tt=i+k;
                    //         if (weight != 1)
                    //             dcs<<weight*dcVarMaps["P"+ std::to_string(tt)];
                    //         else
                    //             dcs<<dcVarMaps["P"+std::to_string(tt)];
                    //         k++;
                    //     }
                    //     dcs<<" ";
                    // }
                    int mcSize=this->roundPcounterIndexSave[0].size() / this->BPTExtWeighted.size();
                    for (int i = 0; i < this->roundPcounterIndexSave.size(); i++) {

                        for (int j=0; j <this->roundPcounterIndexSave[i].size() ; j+=this->BPTExtWeighted.size()) {
                            int k=0;
                            for (auto weight: this->BPTExtWeighted) {
                                int tt=i*currPcounterSize+j+k+1;
                                if (weight != 1)
                                    dcs<<weight*dcVarMaps["P"+ std::to_string(tt)];
                                else
                                    dcs<<dcVarMaps["P"+std::to_string(tt)];
                                k++;
                            }
                            dcs<<" ";
                        }
                        dcs<<"\n";
                    }

                } else {
                    // 不带权重的简单模型
                    // for (int i = 1; i < this->PCounter; i ++) {
                    //     target << "P" << i;
                    //     if (i != this->PCounter - 1) target << " + ";
                    // }
                }
                dcs<<"\n\n xorPCounter\n";
                if (this->xorPCounter>1)
                {
                    for (int i=1;i<this->xorPCounter;i++)
                    {
                        dcs<<dcVarMaps["xorP"+std::to_string(i)];
                        if (i%4==0) dcs<<"\n";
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
        } else if (optimstatus == 3) {
            std::cout << "************************* THE CONSTRUCTED MODEL ARE INFEASIBLE *************************" << std::endl;
        }
    } else if (this->target == "evaluation") {
        if (optimstatus == 2) {
            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << this->targetNdiff << "\n";
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";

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
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j) {
                    if (j%2 == 0)
                        dcs << j/2 << "-th input difference\n";
                    else
                        dcs << (j-1)/2 << "-th output difference\n";
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        dcs << dcVarMaps["A" + std::to_string(this->differentialCharacteristic[j][k])];
                        if ((k+1)%8 == 0)
                            dcs << " ";
                        if (k == this->differentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
            }
            dcs.close();

            std::cout << "***********************************" << std::endl;
            std::cout << "      number of active sboxes  : " << this->targetNdiff << std::endl;
            std::cout << "      clockTime is  : " << clockTime << std::endl;
            std::cout << "      timeTime is  : " << timeTime << std::endl;
            std::cout << "***********************************" << std::endl;
            this->finalResults.push_back(this->targetNdiff);
            this->finalClockTime.push_back(clockTime);
            this->finalTimeTime.push_back(timeTime);
        }
        else if (optimstatus == 3) {
            this->securityFlag = true;
            this->securityRoundNumBound = this->currentRound;
            std::cout << "\n\n\n****************************************************************" << std::endl;
            std::cout << "the block cipher is security enough when the round number is : "
                      << this->currentRound << std::endl;
            std::cout << "****************************************************************\n\n\n" << std::endl;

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


void TruncDiffBPTSWMILP::programGenModel() {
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
                                //当roundCounter为2时，说明已经到达了倒数第2轮
                                //roundCounter是当前还剩的轮数 this->currentRound是当前执行的总轮数
                                //那么this->currentRound-roundCounter就是当前的轮数
                                roundFunctionGenModel(tproc, roundCounter);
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
                        this->PCounter = 1;
                        this->xorPCounter = 1;
                        roundFlag = false;
                        this->differentialCharacteristic.clear();
                        this->roundSboxIndexSave.clear();
                        this->roundPcounterIndexSave.clear();
                        this->roundPboxMIndexSave.clear();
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

void TruncDiffBPTSWMILP::roundFunctionGenModel(const ProcedureHPtr &procedureH,int roundCounter) {
    std::string keyId = procedureH->getParameters().at(1).at(0)->getNodeName().substr(0, procedureH->getParameters().at(1).at(0)->getNodeName().find("0"));
    for (const auto & i : procedureH->getReturns()) {
        if (i->getNodeType() != NodeType::PARAMETER) {
            this->wordSize = Transformer::getNodeTypeSize(i->getNodeType());
            break;
        }
    }

    std::vector<int> currRoundSboxIndex;
    //记录初始Pcounter
    int currPcounter=this->PCounter;
    int currXorPCounter=this->xorPCounter;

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
            if (ele->getLhs()->getNodeName().substr(0, 4) == "sbox") {//这里没有出现过？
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
                    if (outputNum == 0)//?
                        i--;
                    left = procedureH->getBlock().at(i)->getLhs();
                    linearPermuteGenModel(left->getLhs(), left->getRhs(), output,this->currentRound-roundCounter);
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

    //这里是对当前轮的sboxIndex进行保存，通过sbox的输入差分为1，输出差分也为1，所以可以当作是sbox的输出差分
    this->roundSboxIndexSave.push_back(currRoundSboxIndex);


    //记录当前轮的Pcounter使用的个数
    std::vector<int> PcounterIndexSave;
    for (int i=currPcounter;i<this->PCounter;++i) {
        PcounterIndexSave.push_back(i);
    }
    this->roundPcounterIndexSave.push_back(PcounterIndexSave);

    //添加对P-then-S和S-then-P的判断
    //先线性层再Sbox  先Sbox再线性层
    //这里之前没考虑过对于feistel来说，输出差分和sbox的输出差分个数对不上啊？那feisel网络不就一定是false吗 s-p
    bool isPthenS=true;
    //如果pboxM的数量等于blocksize的数量，就是SPN
    if (roundPboxMIndexSave[this->currentRound-roundCounter].size()==currRoundSboxIndex.size())
    {
        // for (int  i=0 ;i<outputC.size();++i) {
        //     if (outputC[i]!=currRoundSboxIndex[i])
        //     {
        //         //如果输出差分和sbox的输入输出不对应，说明为S-then-P结构
        //         //Midori64和SKINNY64都是S-then-P
        //         //CRAFT是P-then-S
        //         isPthenS=false;
        //         break;
        //     }
        // }
        //对于RAIN密码来说，是先MC再SC再SR，也就是非线性层在列混合后，P置换前，那上面的判断就不对了
        //考虑到P置换不引入新的变量，可以通过判断outputC的变量和当前sbox的变量名是否一致来判断
        //可以判断outputC的变量是否完全在sbox的变量中即可，如果有一个不在就是SP，都在就是PS
        for (int i=0;i<outputC.size();++i)
        {
            //如果没找到就是s-then-p;
            if (std::find(currRoundSboxIndex.begin(), currRoundSboxIndex.end(), outputC[i]) == currRoundSboxIndex.end())
            {
                isPthenS=false;
                break;
            }

        }
    }
    else
        //TODO feistel判断
        //feistel 这里的判断也不对了，对于Piccolo来说，意外的是每轮sbox的数量和输出差分的数量一致呢。。。怪不得原来直接判断Piccolo密码不是PthenS。。。
        //但是对于一轮只有一层sbox的密码来说应该没问题？
    // {
    //     //遍历outputC,相当于判断sbox的输出差分是否在outputC中，是否为其子串
    //     isPthenS=false;
    //     for (size_t i = 0; i <= outputC.size() - currRoundSboxIndex.size(); ++i) {
    //         // 检查 A 的子串是否等于 B
    //         if (std::equal(outputC.begin() + i, outputC.begin() + i + currRoundSboxIndex.size(), currRoundSboxIndex.begin())) {
    //             isPthenS=true;
    //             break;
    //         }
    //     }
    // }

    //  比较pboxM的输出是否在sbox中；如果在的话就是p-then-s，如果不在的话就是s-then-p
    {
        isPthenS=false;
        for (int i=0;i<roundPboxMIndexSave[this->currentRound-roundCounter].size();++i)
        {
            //如果找到了就是p-then-s;
            if (std::find(currRoundSboxIndex.begin(), currRoundSboxIndex.end(), roundPboxMIndexSave[this->currentRound-roundCounter][i]) != currRoundSboxIndex.end())
            {
                isPthenS=true;
                break;
            }
        }
    }


    //方法2 应该使用的 S-then-P Midori64 和SKINNY64
    //那就在最后一轮处理，应该是最后一轮的sbox输出和排除最后一轮的PT
    //不是第一轮  &&(this->currentRound-roundCounter>0)
    if (roundCounter==1&&!isPthenS&&(this->currentRound-roundCounter>0))
    {
        //约束 PT'+HW(ΔS out)-k^2小于0
        std::ofstream scons(this->modelPath, std::ios::app);
        if (!scons){
            std::cout << "Wrong file path ! " << std::endl;
        }
        else {
            //要乘权重
            int currPcounterSize=PcounterIndexSave.size();
            if (!this->BPTExtWeighted.empty()) {
                // 使用带权重的S盒
                // 已添加参数统计每轮使用的Pcounter的数量
                for (int i = 1; i < this->PCounter-currPcounterSize; i += this->BPTExtWeighted.size()) {
                    int k = 0;
                    for (auto weight: this->BPTExtWeighted) {
                        if (weight != 1)
                            scons << weight << " P" << i + k;
                        else
                            scons << "P" << i + k;
                        //todo这里也要改
                        if (i + k != this->PCounter - currPcounterSize-1) scons << " + ";
                        k++;
                    }
                }
            } else {
                // 不带权重的简单模型
                for (int i = 1; i < this->PCounter-currPcounterSize; i ++) {
                    scons << "P" << i;
                    if (i != this->PCounter - currPcounterSize-1) scons << " + ";
                }
            }
            //尝试考虑全部的MC概率，只是不考虑最后一轮的xorP概率
            // if (!this->BPTExtWeighted.empty()) {
            //     // 使用带权重的S盒
            //     // 已添加参数统计每轮使用的Pcounter的数量
            //     for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
            //         int k = 0;
            //         for (auto weight: this->BPTExtWeighted) {
            //             if (weight != 1)
            //                 scons << weight << " P" << i + k;
            //             else
            //                 scons << "P" << i + k;
            //             //todo这里也要改
            //             if (i + k != this->PCounter-1) scons << " + ";
            //             k++;
            //         }
            //     }
            // } else {
            //     // 不带权重的简单模型
            //     for (int i = 1; i < this->PCounter; i ++) {
            //         scons << "P" << i;
            //         if (i != this->PCounter -1) scons << " + ";
            //     }
            // }
            //如果存在xor的概率 这里也不能考虑最后一轮的吧

            if (currXorPCounter>1)
            {
                scons << " + ";
                for (int i=1;i<currXorPCounter;i++)
                {
                    scons << "xorP" << i;
                    if (i != currXorPCounter- 1) scons << " + ";
                }
            }

            scons << " + ";
//尝试只看概率，不考虑输出差分的结果

            //blocksize 是k*k吧 就是word的个数
            //todo加一个判断，如果是spn，也就是blocksize==currRoundSboxIndex（先不管sps结构），那么就是直接写
            //spn
            if (this->blockSize==currRoundSboxIndex.size())
            {
                for (int i = 0; i < currRoundSboxIndex.size()-1; ++i) {
                    scons << "A" << currRoundSboxIndex[i] << " + ";
                }
                scons << "A" << currRoundSboxIndex[currRoundSboxIndex.size()-1] << " <= "<<this->blockSize-1 <<"\n";
            }
            else //feistel，这里就是clefia
                //sbox的话只有一半，那这不对啊，
            {
                //对于只有s-p的来说，上一轮的输出差分其实就是下一轮sbox的输出
                int DClength=this->differentialCharacteristic.size()-2;
                if (DClength>-1)//至少是第二轮才可以
                {
                    for (int i=0;i < this->differentialCharacteristic[DClength].size()-1;i++)
                    {
                        scons << "A" << this->differentialCharacteristic[DClength][i] << " + ";
                    }
                    scons << "A" << differentialCharacteristic[DClength][this->differentialCharacteristic[DClength].size()-1] << " <= "<<this->blockSize-1 <<"\n";
                }
                // scons << "A" << differentialCharacteristic[DClength][this->differentialCharacteristic[DClength].size()-1] << " <= "<<this->blockSize-1 <<"\n";

                // scons << "A" << currRoundSboxIndex[currRoundSboxIndex.size()-1] << " <= "<<currRoundSboxIndex.size()-1 <<"\n";
            }

            scons.close();
        }
    }

//     //尝试把PT‘改为PT
//     if (roundCounter==1&&!isPthenS&&(this->currentRound-roundCounter>0))
//     {
//         //约束 PT'+HW(ΔS out)-k^2小于0
//         std::ofstream scons(this->modelPath, std::ios::app);
//         if (!scons){
//             std::cout << "Wrong file path ! " << std::endl;
//         } else {
//             //要乘权重
//             // int currPcounterSize=PcounterIndexSave.size();
//             if (!this->BPTExtWeighted.empty()) {
//                 // 使用带权重的S盒
//                 // 已添加参数统计每轮使用的Pcounter的数量
//                 for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
//                     int k = 0;
//                     for (auto weight: this->BPTExtWeighted) {
//                         if (weight != 1)
//                             scons << weight << " P" << i + k;
//                         else
//                             scons << "P" << i + k;
//                         //todo这里也要改
//                         if (i + k != this->PCounter -1) scons << " + ";
//                         k++;
//                     }
//                 }
//             } else {
//                 // 不带权重的简单模型
//                 for (int i = 1; i < this->PCounter; i ++) {
//                     scons << "P" << i;
//                     if (i != this->PCounter -1) scons << " + ";
//                 }
//             }
//
//             //如果存在xor的概率 这里也不能考虑最后一轮的吧
//             if (xorPCounter>1)
//             {
//                 scons << " + ";
//                 for (int i=1;i<this->xorPCounter;i++)
//                 {
//                     scons << "xorP" << i;
//                     if (i != xorPCounter- 1) scons << " + ";
//                 }
//
//             }
//             scons << " + ";
// //尝试只看概率，不考虑输出差分的结果
//
//             //blocksize 是k*k吧 就是word的个数
//             //todo加一个判断，如果是spn，也就是blocksize==currRoundSboxIndex（先不管sps结构），那么就是直接写
//             //spn
//             if (this->blockSize==currRoundSboxIndex.size())
//             {
//                 for (int i = 0; i < currRoundSboxIndex.size()-1; ++i) {
//                     scons << "A" << currRoundSboxIndex[i] << " + ";
//                 }
//                 scons << "A" << currRoundSboxIndex[currRoundSboxIndex.size()-1] << " <= "<<this->blockSize-1 <<"\n";
//             }
//             else //feistel，这里就是clefia
//                 //sbox的话只有一半，那这不对啊，
//             {
//                 //对于只有s-p的来说，上一轮的输出差分其实就是下一轮sbox的输出
//                 int DClength=this->differentialCharacteristic.size()-2;
//                 if (DClength>-1)//至少是第二轮才可以
//                 {
//                     for (int i=0;i < this->differentialCharacteristic[DClength].size()-1;i++)
//                     {
//                         scons << "A" << this->differentialCharacteristic[DClength][i] << " + ";
//                     }
//                     scons << "A" << differentialCharacteristic[DClength][this->differentialCharacteristic[DClength].size()-1] << " <= "<<this->blockSize-1 <<"\n";
//                 }
//                 // scons << "A" << differentialCharacteristic[DClength][this->differentialCharacteristic[DClength].size()-1] << " <= "<<this->blockSize-1 <<"\n";
//
//                 // scons << "A" << currRoundSboxIndex[currRoundSboxIndex.size()-1] << " <= "<<currRoundSboxIndex.size()-1 <<"\n";
//             }
//
//             scons.close();
//         }
//     }


    //我感觉他的约束就是有问题啊唉
    //试一试用考虑倒数第二轮的Δsout和全部的PT？
    //方法1 应该使用的 P-then-S CRAFT
    //SPS在PthenS里啊
    if (roundCounter==1&&isPthenS)
        // if (roundCounter==1)
    {
        //约束 PT+HW(Δout)-k^2<0
        std::ofstream scons(this->modelPath, std::ios::app);
        if (!scons){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            //要乘权重
            if (!this->BPTExtWeighted.empty()) {
                // 使用带权重的S盒
                for (int i = 1; i < this->PCounter; i += this->BPTExtWeighted.size()) {
                    int k = 0;
                    for (auto weight: this->BPTExtWeighted) {
                        if (weight != 1)
                            scons << weight << " P" << i + k;
                        else
                            scons << "P" << i + k;
                        if (i + k != this->PCounter - 1) scons << " + ";
                        k++;
                    }
                }
            } else {
                // 不带权重的简单模型
                for (int i = 1; i < this->PCounter; i ++) {
                    scons << "P" << i;
                    if (i != this->PCounter - 1) scons << " + ";
                }
            }

            //如果存在xor的概率
            if (this->xorPCounter>1)
            {
                scons << " + ";
                for (int i=1;i<this->xorPCounter;i++)
                {
                    scons << "xorP" << i;
                    if (i != this->xorPCounter - 1) scons << " + ";
                }
            }

            // //额外处理第一轮的约束
            if (this->PCounter>1) scons << " + ";

                for (int i = 0; i < outputC.size()-1; ++i) {
                    scons << "A" << outputC[i] << " + ";
                }
                //blocksize 应该就是k*k吧
                scons << "A" << outputC[outputC.size()-1];

            scons<< " <= "<<this->blockSize-1 <<"\n";
            scons.close();
        }
    }

    //限制最后一轮的输出差分不全为1，也就是输出差分<k^2
    //这里限制的应该也是轮函数的输出差分？
    //对于feistel网络，应该限制的是最后一轮轮函数的输出差分<blocksize/2
    //sp网络轮函数的输出差分是p后的，sps网络则是s，emmm
    //但是编码都是A，但是都和outputC对不上，或许我可以比较p和s层的ACounter的最大值的大小？
    //todo：那就要在一个统计当前线性层的index了
    if (roundCounter==1)
    {
        std::ofstream scons(this->modelPath, std::ios::app);
        if (!scons){
            std::cout << "Wrong file path ! " << std::endl;
        } else {
            //加
            for (int i = 0; i < outputC.size()-1; ++i) {
                scons << "A" << outputC[i] << " + ";
            }
            scons << "A" << outputC[outputC.size()-1] << " <= "<<this->blockSize-1<<"\n";
            // scons << "A" << outputC[outputC.size()-1] << " = "<<1<<"\n";

            //CLEFIA尝试
            // scons << "A" << outputC[0] <<" = 1\n";
            // for (int i = 1; i < outputC.size()-1; ++i) {
            //     scons << "A" << outputC[i] << " + ";
            // }
            // scons << "A" << outputC[outputC.size()-1] << " = "<<0<<"\n";

            scons.close();
        }
    }




    //限制每轮的输入差分都至少有一个1，那也就是sbox 这个没必要 只要第一轮有输入为1就可以了
    // std::ofstream scons(this->modelPath, std::ios::app);
    // if (!scons){
    //     std::cout << "Wrong file path ! " << std::endl;
    // } else
    // {
    //     for (int i = 0; i < currRoundSboxIndex.size()-1; ++i) {
    //         scons << "A" << currRoundSboxIndex[i] << " + ";
    //     }
    //     //blocksize 应该就是k*k吧 就是word的个数，没问题
    //     scons << "A" << currRoundSboxIndex[currRoundSboxIndex.size()-1] << " >= 1\n";
    //     scons.close();
    // }

}

void TruncDiffBPTSWMILP::XORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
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
    switch (this->xorConSel) {
        case 1:
            // TruncDiffBPTMILPcons::wXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, dCounter);
            TruncDiffBPTMILPcons::wXorC3(this->modelPath, inputIdx1, inputIdx2, outputIdx, dCounter,xorPCounter);
            break;
        case 2:
            TruncDiffBPTMILPcons::wXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
        default:
            TruncDiffBPTMILPcons::wXorC3(this->modelPath, inputIdx1, inputIdx2, outputIdx, dCounter,xorPCounter);
    }
}

void TruncDiffBPTSWMILP::ANDandORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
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
    TruncDiffBPTMILPcons::wAndOrC(this->modelPath, inputIdx1, inputIdx2, outputIdx);
}


void TruncDiffBPTSWMILP::PboxGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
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


void TruncDiffBPTSWMILP::linearPermuteGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
                                       const vector<ThreeAddressNodePtr> &output,const int curRoundNumber) {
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

    //记录当前的轮pboxM的index
    //如果没有的话就直接加入
    if (this->roundPboxMIndexSave.size()<curRoundNumber+1)
    {
        this->roundPboxMIndexSave.push_back(outputIdx);
    }
    //如果已经有的话就拼接
    else
    {
        this->roundPboxMIndexSave[curRoundNumber].insert(this->roundPboxMIndexSave[curRoundNumber].end(), outputIdx.begin(), outputIdx.end());
    }


    if (this->cipherName == "MIBS_word_wise")
        this->branchNumMin[pbox->getNodeName()] = 5;
    int extLen=this->BPTExtWeighted.size();
    switch (this->linearConSel) {
        case 1:
            // TruncDiffBPTMILPcons::wLinearC1(this->modelPath, inputIdx, outputIdx, dCounter, branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
            TruncDiffBPTMILPcons::wLinearBPT(this->modelPath, inputIdx, outputIdx, dCounter, branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()],this->PCounter,this->BPTIneqs[pbox->getNodeName()], extLen);

            break;
        case 2:
            TruncDiffBPTMILPcons::wLinearC2(this->modelPath, inputIdx, outputIdx, dCounter, branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
            break;
        default:
            //TruncDiffBPTMILPcons::wLinearC1(this->modelPath, inputIdx, outputIdx, dCounter, branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
            TruncDiffBPTMILPcons::wLinearBPT(this->modelPath, inputIdx, outputIdx, dCounter, branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()],this->PCounter,this->BPTIneqs[pbox->getNodeName()],extLen);

    }
}

void TruncDiffBPTSWMILP::AddGenModel(vector<ThreeAddressNodePtr> &input1, vector<ThreeAddressNodePtr> &input2,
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

    //这里也用到了xor，那也先用建模后的，之后再考虑
    for (int i = 0; i < inputIdx1.size(); ++i) {
        switch (xorConSel) {
            case 1:
                TruncDiffBPTMILPcons::wXorC3(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter,xorPCounter);
                //TruncDiffBPTMILPcons::wXorC1(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter);
                break;
            case 2:
                TruncDiffBPTMILPcons::wXorC2(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i]);
                break;
            default:
                TruncDiffBPTMILPcons::wXorC3(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter,xorPCounter);
                //TruncDiffBPTMILPcons::wXorC1(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter);
        }
    }
}



bool TruncDiffBPTSWMILP::isConstant(ThreeAddressNodePtr threeAddressNodePtr) {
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

