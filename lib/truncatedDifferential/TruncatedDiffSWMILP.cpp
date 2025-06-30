//
// Created by Septi on 6/6/2023.
//

#include "truncatedDifferential/TruncatedDiffSWMILP.h"

extern std::map<std::string, std::vector<int>> allBox;
extern map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;


TruncatedDiffSWMILP::TruncatedDiffSWMILP(const vector<ProcedureHPtr>& procedureHs, std::string target)
    : procedureHs(procedureHs), target(move(target))
{
    this->Box = allBox;
    this->cipherName = ::cipherName;
}

void TruncatedDiffSWMILP::MGR()
{
    preprocess(pboxM, Ffm);

    this->finalResults.clear();
    this->finalClockTime.clear();
    this->finalTimeTime.clear();

    this->pathPrefix += target + "/";
    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix;
    this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix;
    this->diffCharacteristicPath = this->pathPrefix + "truncatedDifferentialCharacteristics/" + this->pathSuffix;
    system(("mkdir -p " + this->modelPath).c_str());
    system(("mkdir -p " + this->resultsPath).c_str());
    system(("mkdir -p " + this->diffCharacteristicPath).c_str());
    this->finalResultsPath = this->resultsPath + this->cipherName + "_FinalResults.txt";
    system(("touch " + this->finalResultsPath).c_str());

    for (int i = this->startRound; i <= endRound; ++i)
    {
        if (this->securityFlag)
            break;

        this->currentRound = i;
        std::cout << "\n **************** CURRENT MAX ROUOND : " << this->currentRound << "  **************** \n" <<
            std::endl;
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
            "_round_model.lp";
        this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix + std::to_string(this->currentRound) +
            "_round_results.txt";
        system(("touch " + this->modelPath).c_str());
        system(("touch " + this->resultsPath).c_str());
        this->diffCharacteristicPath = this->pathPrefix + "truncatedDifferentialCharacteristics/" + this->pathSuffix +
            std::to_string(this->currentRound) + "_round_differential_characteristic.txt";
        system(("touch " + this->diffCharacteristicPath).c_str());

        system(("rm " + this->modelPath).c_str());
        if (this->target == "cryptanalysisTruncatedDifferencial")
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
        double timeTime = difftime(end_time, star_time);
        finalTotalRoundClockTime.push_back(clockTime);
        finalTotalRoundTimeTime.push_back(timeTime);

        this->tanNameMxIndex.clear();
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();
        this->dCounter = 1; //DEBUG :[]这里添加mCounter?和tCounter？有必要吗，有的
        this->ACounter = 1;
        this->MCounter = 1;
        this->TCounter = 1;
        this->differentialCharacteristic.clear();
        this->truncatedDifferentialCharacteristic.clear();
        this->roundSboxIndexSave.clear(); //todo：没搞懂这个的作用
        this->sboxFindFlag = false;
        this->sboxIndexSave.clear();
        std::ofstream fResults(this->finalResultsPath, std::ios::trunc);
        if (!fResults)
        {
            std::cout << "Wrong file path ! " << std::endl;
        }
        else
        {
            if (this->target == "cryptanalysisTruncatedDifferencial")
            {
                fResults << " ***************** FINAL RESULTS ***************** \n\n";
                for (int j = 0; j < finalResults.size(); ++j)
                {
                    fResults << "Results Of " << j + 1 << " Rounds : \n";
                    fResults << "\tObj : " << finalResults[j] << "\n";
                    fResults << "\tclockTime : " << finalClockTime[j] << "\n";
                    fResults << "\ttimeTime : " << finalTimeTime[j] << "\n\n";
                }
                fResults << " ***************** FINAL RESULTS ***************** \n";
            }
            else if (this->target == "evaluation")
            {
                fResults << "-------------------------- FINAL RESULTS -------------------------- \n\n";
                for (int j = 0; j <= this->finalResults.size(); ++j)
                {
                    if (j == this->securityRoundNumBound - 1)
                    {
                        fResults << "\n****************************************************************\n";
                        fResults << "the block cipher is security enough when the round number is : " << j + 1 << "\n";
                        fResults << "****************************************************************\n\n\n\n";

                        fResults << "***************** Results Of " << j + 1 << " Rounds *****************\n";
                        // fResults << "\tnumber of active sboxes for security bounding : " << this->finalResults[j] << "\n";
                        fResults << "\tnumber of target active sboxes for security bounding : " << this->targetNdiff <<
                            "\n";
                        fResults << "\tclockTime : " << this->finalClockTime[j] << "\n";
                        fResults << "\ttimeTime : " << this->finalTimeTime[j] << "\n\n";
                        // 加上不可解模型求解时间的所有时间
                        fResults << "\ttotalRoundClockTime : " << finalTotalRoundClockTime[j] << "\n";
                        fResults << "\ttotalRoundTimeTime : " << finalTotalRoundTimeTime[j] << "\n\n\n";
                    }
                    else
                    {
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
    if (target == "cryptanalysisTruncatedDifferencial")
    {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i)
        {
            std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
            std::cout << "\tObj : " << this->finalResults[i] << std::endl;
            std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
            std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
        }
        std::cout << " ***************** FINAL RESULTS ***************** \n" << std::endl;
    }
    else if (target == "evaluation")
    {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i)
        {
            if (i == this->securityRoundNumBound - 1)
            {
                std::cout << "\n\n****************************************************************" << std::endl;
                std::cout << "the block cipher is security enough when the round number is : " << i + 1 << std::endl;
                std::cout << "****************************************************************\n\n\n" << std::endl;

                std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
                std::cout << "\tnumber of target active sboxes for security bounding : " << this->targetNdiff << "\n";
                std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
                std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
            }
            else
            {
                std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
                std::cout << "\tnumber of active sboxes : " << this->finalResults[i] << std::endl;
                std::cout << "\tclockTime : " << this->finalClockTime[i] << std::endl;
                std::cout << "\ttimeTime : " << this->finalTimeTime[i] << std::endl << std::endl;
            }
        }
        std::cout << " ***************** FINAL RESULTS ***************** \n" << std::endl;
    }
}


void TruncatedDiffSWMILP::cryptanalysis()
{
    programGenModel();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model, line;
    while (getline(file, line)) { model += line + "\n"; }
    file.close();

    if (model != "")
    {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target)
        {
            std::cout << "Wrong file path ! " << std::endl;
        }
        else
        {
            //todo:最小化的是sbox,这里不对啊，我实际要最小化的是t或者m，那，那sboxIndexSave可以表示对应的m吗,应该可以吧，至少第一轮？
            //不对，我直接T计数就好了
            target << "Minimize\n";
            for (int i = 1; i < this->TCounter; ++i)
            {
                target << "T" << i;
                if (i != this->TCounter - 1)
                {
                    target << " + ";
                }
            }
            //这里本来统计的是sbox，也就是说，T是跟sbox绑定的对应的输入和M绑定的，唉，但是M不用绑定？【用吗】
            // for (int i = 0; i < sboxIndexSave.size(); ++i)
            // {
            //     target << "A" << sboxIndexSave[i];
            //     if (i != sboxIndexSave.size() - 1)
            //     {
            //         target << " + ";
            //     }
            // }
            target << "\n" << "Subject To\n";
            // 约束每轮的A都大于1，以及M不能全部为1
            // for (int i = 0; i < this->roundSboxIndexSave.size(); ++i) {
            //
            //     for (int k = 0; k < this->roundSboxIndexSave[i].size()-1; ++k) {
            //         target << "A" << this->roundSboxIndexSave[i][k];
            //        target << " + ";
            //     }
            //     target << "A" << this->roundSboxIndexSave[i][this->roundSboxIndexSave[i].size()-1]<<" >= 1\n";
            // }
            // for (int i = 1; i < this->MCounter-1; ++i) {
            //         target << "M" << i;
            //         target << " + ";
            // }
            // target << "M" << this->MCounter-1<<" < "<< this->MCounter-1<<"\n";
            target << model;
            target.close();
        }
    }
    std::ofstream binary(this->modelPath, std::ios::app);
    if (!binary)
    {
        std::cout << "Wrong file path ! " << std::endl;
    }
    else
    {
        //debug :这里要加上M
        binary << "Binary\n";
        for (int i = 1; i < this->dCounter; ++i)
            binary << "d" << i << "\n";
        for (int i = 1; i < this->ACounter; ++i)
            binary << "A" << i << "\n";
        for (int i = 1; i < this->MCounter; ++i)
            binary << "M" << i << "\n";
        for (int i = 1; i < this->TCounter; ++i)
            binary << "T" << i << "\n";
        binary << "End";
        binary.close();
    }
}


void TruncatedDiffSWMILP::evaluation()
{
    if (this->evaluationSize == 0)
        this->evaluationSize = this->blockSize;
    this->targetNdiff = int(ceil(this->currentRound * ((this->evaluationSize / this->sboxMDP) / this->totalRoundNum))) -
        1;

    programGenModel();

    std::ifstream file;
    file.open(this->modelPath);
    std::string model, line;
    while (getline(file, line)) { model += line + "\n"; }
    file.close();

    if (model != "")
    {
        std::ofstream target(this->modelPath, std::ios::trunc);
        if (!target)
        {
            std::cout << "Wrong file path ! " << std::endl;
        }
        else
        {
            target << "Subject To\n";
            for (int i = 0; i < sboxIndexSave.size(); ++i)
            {
                target << "A" << sboxIndexSave[i];
                if (i != sboxIndexSave.size() - 1)
                {
                    target << " + ";
                }
            }
            target << " <= " << this->targetNdiff << "\n";

            if (this->speedup1)
            {
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j)
                {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k)
                    {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << "A" << std::to_string(this->differentialCharacteristic[j][k]) << " + ";
                        else
                            target << "A" << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    if (this->differentialCharacteristic[j].size() > 0) target << " >= 1\n";
                }
            }
            else
            {
                for (int i = 0; i < this->blockSize; ++i)
                {
                    if (i != this->blockSize - 1)
                        target << "A" << std::to_string(i + 1) << " + ";
                    else
                        target << "A" << std::to_string(i + 1);
                }
                target << " >= 1\n";
            }

            if (this->speedup2)
            {
                for (int i = 0; i < this->finalResults.size(); ++i)
                {
                    for (int j = this->currentRound - i - 1; j < this->currentRound; ++j)
                    {
                        for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k)
                        {
                            target << "A" << this->roundSboxIndexSave[j][k];
                            if (k != this->roundSboxIndexSave[j].size() - 1) target << " + ";
                        }
                        if (j != this->currentRound - 1) target << " + ";
                    }
                    target << " - " << this->finalResults[i] << " >= 0\n";
                }

                for (int i = 0; i < this->finalResults.size(); ++i)
                {
                    for (int j = 0; j < i + 1; ++j)
                    {
                        for (int k = 0; k < this->roundSboxIndexSave[j].size(); ++k)
                        {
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
    if (!binary)
    {
        std::cout << "Wrong file path ! " << std::endl;
    }
    else
    {
        binary << "Binary\n";
        for (int i = 1; i < dCounter; ++i)
            binary << "d" << i << "\n";
        for (int i = 1; i < ACounter; ++i)
            binary << "A" << i << "\n";
        for (int i = 1; i < MCounter; ++i)
            binary << "M" << i << "\n";
        for (int i = 1; i < TCounter; ++i)
            binary << "T" << i << "\n";
        binary << "End";
        binary.close();
    }
}

//todo:修改对齐
void TruncatedDiffSWMILP::solver()
{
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
    double timeTime = difftime(end_time, star_time);

    if (this->target == "cryptanalysisTruncatedDifferencial")
    {
        if (optimstatus == 2)
        {
            result = model.get(GRB_DoubleAttr_ObjVal);

            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << result << "\n";
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";

            map<std::string, int> dcVarMaps;
            GRBVar* a = model.getVars();
            int varNum = model.get(GRB_IntAttr_NumVars);
            for (int i = 0; i < varNum; ++i)
            {
                f << a[i].get(GRB_StringAttr_VarName) << " = " << a[i].get(GRB_DoubleAttr_X) << "\n";
                dcVarMaps[a[i].get(GRB_StringAttr_VarName)] = int(a[i].get(GRB_DoubleAttr_X));
            }
            f.close();

            std::ofstream dcs(this->diffCharacteristicPath, std::ios::trunc);
            if (!dcs)
            {
                std::cout << "Wrong file path ! " << std::endl;
            }
            else
            {
                //todo：这里要对齐，感觉乍一看没问题，为什么输出全为0？已修改
                //是不是因为没有把MILP生成的结果写进来啊   直观的感觉，原先的第ith就不是很对啊。
                //先输出截断输入差分
                // dcs << "input truncated difference\n";
                // for (int k = 0; k < this->differentialCharacteristic[0].size(); ++k)
                // {
                //     dcs << "A" + std::to_string(this->differentialCharacteristic[0][k]) + " ";
                //     if ((k + 1) % 8 == 0)
                //         dcs << " ";
                //     if (k == this->differentialCharacteristic[0].size() - 1)
                //         dcs << "\n";
                // }
                // for (int k = 0; k < this->differentialCharacteristic[0].size(); ++k)
                // {
                //     dcs << dcVarMaps["A" + std::to_string(this->differentialCharacteristic[0][k])];
                //     if ((k + 1) % 8 == 0)
                //         dcs << " ";
                //     if (k == this->differentialCharacteristic[0].size() - 1)
                //         dcs << "\n";
                // }
                // 再输出后面的
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j)
                {
                    if (j % 2 == 0)
                        dcs << j / 2 << "-th input difference\n";
                    else
                        dcs << (j - 1) / 2 << "-th output difference\n";
                    //原来把截断输入差分和sbox的输入分开：
                    // if (j % 2 == 1)
                    //     dcs << (j - 1) / 2 << "-th input difference\n";
                    // else
                    //     dcs << (j - 2) / 2 << "-th output difference\n";
                    // for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k)
                    // {
                    //     dcs << "A" + std::to_string(this->differentialCharacteristic[j][k]) + " ";
                    //     if ((k + 1) % 8 == 0)
                    //         dcs << " ";
                    //     if (k == this->differentialCharacteristic[j].size() - 1)
                    //         dcs << "\n";
                    // }
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k)
                    {
                        dcs << dcVarMaps["A" + std::to_string(this->differentialCharacteristic[j][k])] ;
                        if ((k + 1) % 8 == 0)
                            dcs << " ";
                        if (k == this->differentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
                dcs << "\nM: \n";
                //把m给输出，我想想怎么实现
                //2轮的话，明明只有2个M，为什么输出了三次？因为忘记clear了。。。
                //dcs <<this->truncatedDifferentialCharacteristic.size()-1<<" round\n";
                for (int j = 0; j < this->truncatedDifferentialCharacteristic.size(); ++j)
                {
                    dcs << j << "-th round\n";
                    for (int k = 0; k < this->truncatedDifferentialCharacteristic[j].size(); ++k)
                    {
                        dcs << dcVarMaps["M" + std::to_string(this->truncatedDifferentialCharacteristic[j][k])];
                        if ((k + 1) % 8 == 0)
                            dcs << " ";
                        if (k == this->truncatedDifferentialCharacteristic[j].size() - 1)
                            dcs << "\n";
                    }
                }
                //输出截断特征：
                dcs << "\ntruncated differential: \n";
                for (int j = 0; j < this->truncatedDifferentialCharacteristic.size(); ++j)
                {
                    dcs << j << "-th round\n";
                    for (int k = 0; k < this->truncatedDifferentialCharacteristic[j].size(); ++k)
                    {
                        int x=0;
                        if (j<this->truncatedDifferentialCharacteristic.size()-1)
                        {
                            x=dcVarMaps["A" + std::to_string(this->differentialCharacteristic[j*2][k])] ;
                        }
                        else
                        {
                            x=dcVarMaps["A" + std::to_string(this->differentialCharacteristic[j*2-1][k])] ;
                        }
                        int m=dcVarMaps["M" + std::to_string(this->truncatedDifferentialCharacteristic[j][k])];
                        if (m==0)
                        {
                            dcs <<"?";
                        }
                        else
                        {
                            m=m&x;
                            dcs<<m;
                        }

                       // dcs << dcVarMaps["M" + std::to_string(this->truncatedDifferentialCharacteristic[j][k])];
                        if ((k + 1) % 8 == 0)
                            dcs << " ";
                        if (k == this->truncatedDifferentialCharacteristic[j].size() - 1)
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
        }
        else if (optimstatus == 3)
        {
            std::cout << "************************* THE CONSTRUCTED MODEL ARE INFEASIBLE *************************" <<
                std::endl;
        }
    }
    else if (this->target == "evaluation")
    {
        if (optimstatus == 2)
        {
            std::ofstream f(this->resultsPath, std::ios::trunc);
            f << "solving the MILP " << this->modelPath << "\n";
            f << "obj is : " << this->targetNdiff << "\n";
            f << "clock time : " << clockTime << "s\n";
            f << "time time : " << timeTime << "s\n";

            map<std::string, int> dcVarMaps;
            GRBVar* a = model.getVars();
            int varNum = model.get(GRB_IntAttr_NumVars);
            for (int i = 0; i < varNum; ++i)
            {
                f << a[i].get(GRB_StringAttr_VarName) << " = " << a[i].get(GRB_DoubleAttr_X) << "\n";
                dcVarMaps[a[i].get(GRB_StringAttr_VarName)] = int(a[i].get(GRB_DoubleAttr_X));
            }
            f.close();

            std::ofstream dcs(this->diffCharacteristicPath, std::ios::trunc);
            if (!dcs)
            {
                std::cout << "Wrong file path ! " << std::endl;
            }
            else
            {
                for (int j = 0; j < this->differentialCharacteristic.size(); ++j)
                {
                    if (j % 2 == 0)
                        dcs << j / 2 << "-th input difference\n";
                    else
                        dcs << (j - 1) / 2 << "-th output difference\n";
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k)
                    {
                        dcs << dcVarMaps["x" + std::to_string(this->differentialCharacteristic[j][k])];
                        if ((k + 1) % 8 == 0)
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
        else if (optimstatus == 3)
        {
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

// 为每一轮密码分析或评估过程生成模型 遍历找到主函数
void TruncatedDiffSWMILP::programGenModel()
{
    int roundCounter = this->currentRound;
    for (const auto& proc : this->procedureHs)
    {
        if (proc->getName() == "main")
        {
            //是否为main函数，是处理round的入口点
            std::string roundFuncId;
            bool newRoundFlag = false;
            int tempSizeCounter = 0;
            int roundFlag = false, modelCheckFlag = true;
            for (const auto& ele : proc->getBlock())
            {
                if (ele->getLhs()->getNodeType() == UINT)
                {
                    //是否为新的一轮的开始
                    newRoundFlag = true;
                    continue;
                }
                if (newRoundFlag and roundCounter > 0)
                {
                    //是否开始了新轮次，并且是否还有剩余的轮次需要处理。它确保新轮次中的元素被正确处理。
                    if (ele->getNodeName() == "plaintext_push") //计算块的大小
                        tempSizeCounter++;
                    if (ele->getOp() == ASTNode::CALL)
                    {
                        //函数调用：识别轮次函数并对轮函数建模
                        this->blockSize = tempSizeCounter;
                        tempSizeCounter = 0;
                        roundFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
                        for (const auto& tproc : procedureHs)
                        {
                            if (tproc->getName() == roundFuncId)
                            {
                                //如果roundCounter==1的话，就进行对最后一轮的output的M约束
                                roundFunctionGenModel(tproc, roundCounter);
                                roundFlag = true;
                                break;
                            }
                        }
                        newRoundFlag = false;
                        roundCounter--;
                    }
                } //当前第i轮已经完成了，可以返回去进行i+1轮
                if (roundFlag and modelCheckFlag)
                {
                    std::ifstream file;
                    file.open(modelPath);
                    std::string model, line;
                    while (getline(file, line)) model = model + line + "\n";
                    file.close();
                    if (model == "")
                    {
                        //如果读入的模型文件为空，重置内部数据结构以备下一个轮次
                        // initial for next round;
                        this->tanNameMxIndex.clear();
                        this->rtnMxIndex.clear();
                        this->rtnIdxSave.clear();
                        this->dCounter = 1;
                        this->ACounter = 1; //需要加一个MCouter和BCounter表示Mask和（第一轮的输入差分/其他轮的输出差分）
                        this->MCounter = 1;
                        this->TCounter = 1;
                        roundFlag = false;
                        this->differentialCharacteristic.clear();
                        this->truncatedDifferentialCharacteristic.clear();
                        this->roundSboxIndexSave.clear();
                        this->sboxFindFlag = false;
                        this->sboxIndexSave.clear();
                    }
                    else
                        modelCheckFlag = false;
                }
            }
            break;
        }
    }
}

//找到衔接的部分然后debug
//在这里除了第一轮外，是不知道当前轮是否为最后一轮的，那么要么加一个传参，要么加一个全局变量，传参吧
void TruncatedDiffSWMILP::roundFunctionGenModel(const ProcedureHPtr& procedureH, const int& roundCounter)
{
    std::string keyId = procedureH->getParameters().at(1).at(0)->getNodeName().substr(
        0, procedureH->getParameters().at(1).at(0)->getNodeName().find("0"));
    for (const auto& i : procedureH->getReturns())
    {
        if (i->getNodeType() != NodeType::PARAMETER)
        {    //todo：wordsize这个参数的作用是什么？不会是和sbox的关系吧，半字节/一个字节？但是师兄实现的时候应该已经每个sbox对应一个输入了吧。。。
            this->wordSize = Transformer::getNodeTypeSize(i->getNodeType());
            break;
        }
    }


    //记录M和实际输入差分的映射关系，再后面约束T的时候会用到
    std::map<int, int> MaskIdxtoInputCIdx;
    // 记录当前sbox对应的Idx
    std::vector<int> currRoundSboxIndex;
    //如果rtnIdxSave不为空，（不是第一轮）从tan中取出上一轮生成的输出差分的idx，作为下一轮的输入
    if (!this->rtnIdxSave.empty())
    {
        std::vector<int> inputC; //下一轮的输入差分
        std::vector<int> outputC; //上一轮的输出截断差分
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
        {
            //将output绑定上一轮的输出
            outputC.push_back(this->rtnIdxSave[i]);
        }
        //tanNameMxIndex 应该存的是 上一轮的输出和M约束后 得到的idx
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
        {
            //如果是根据tanNameMxIndex来的，那么生成的特征中，是实际的轮的输入输出差分，也就是跟M约束后的输入，和每轮的实际输出差分
            this->tanNameMxIndex[procedureH->getParameters().at(2).at(i)->getNodeName()] = this->ACounter;
            inputC.push_back(this->ACounter);
            this->ACounter++;
        }
        this->differentialCharacteristic.push_back(inputC);
        //inputC是当前轮的差分特征，对应的是A1-A16， 输出化第一轮的差分特征

        //currentRound 不是第一轮也不是最后一轮
        // DiffInGenModel(outputC, inputC, 1);
        std::vector<int> maskTruncatedC;
        for (int i = 0; i < outputC.size(); i++)
        {
            maskTruncatedC.push_back(MCounter);
            //绑定M和实际的轮输入X :根据sbox的idx找到M的idx
            MaskIdxtoInputCIdx[inputC[i]] = maskTruncatedC[i];
            MCounter++;
        }
        this->truncatedDifferentialCharacteristic.push_back(maskTruncatedC);
        //这里只考虑M和X、Y的关系
        TruncatedDiffMILPcons::outMtoIn(this->modelPath, inputC, outputC, maskTruncatedC);
        this->rtnIdxSave.clear();
        this->rtnMxIndex.clear();
    }
    else  //第一轮的时候，对m和x没有任何约束
    {
        //截断差分的输入差分
        // std::vector<int> inputTruncatedC;
        //实际输入到sbox的输入差分，是inputTruncatedC和M约束后得到
        std::vector<int> inputC;
        //todo：先生成截断差分的输入差分
        // for (const auto& i : procedureH->getParameters().at(2))
        // {
        //     inputTruncatedC.push_back(this->ACounter);
        //     this->ACounter++;
        // }
        // this->differentialCharacteristic.push_back(inputTruncatedC);
        // //记录一下当前的ACounter到第几个
        int currentACounter = this->ACounter;
        //实现第一轮，只用改动这里就可以了；第一轮的话， procedureH->getParameters().at(2) 这里每个i对应的都是input，Acounter初始值是1，input_0对应A1
        for (const auto& i : procedureH->getParameters().at(2))
        {
            this->tanNameMxIndex[i->getNodeName()] = this->ACounter;
            inputC.push_back(this->ACounter);
            this->ACounter++;
        }

        std::vector<int> maskTruncatedC;
        for (int i = 0; i < inputC.size(); i++)
        {
            maskTruncatedC.push_back(MCounter);
            //绑定M和实际的轮输入X
            MaskIdxtoInputCIdx[inputC[i]] = maskTruncatedC[i];
            MCounter++;
        }
        this->truncatedDifferentialCharacteristic.push_back(maskTruncatedC);
        //这里只考虑M和X、Y的关系
      //  TruncatedDiffMILPcons::outMtoIn(this->modelPath, inputC, inputTruncatedC, maskTruncatedC);
        this->differentialCharacteristic.push_back(inputC); //输出对齐的时候要注意了

        //第一轮实现 生成三个约束？
        // DiffInGenModel(inputTruncatedC, inputC, 0);
    }
    // {
    //     //截断差分的输入差分
    //     std::vector<int> inputTruncatedC;
    //     //实际输入到sbox的输入差分，是inputTruncatedC和M约束后得到
    //     std::vector<int> inputC;
    //     //todo：先生成截断差分的输入差分
    //     for (const auto& i : procedureH->getParameters().at(2))
    //     {
    //         inputTruncatedC.push_back(this->ACounter);
    //         this->ACounter++;
    //     }
    //     this->differentialCharacteristic.push_back(inputTruncatedC);
    //     //记录一下当前的ACounter到第几个
    //     int currentACounter = this->ACounter;
    //     //实现第一轮，只用改动这里就可以了；第一轮的话， procedureH->getParameters().at(2) 这里每个i对应的都是input，Acounter初始值是1，input_0对应A1
    //     for (const auto& i : procedureH->getParameters().at(2))
    //     {
    //         this->tanNameMxIndex[i->getNodeName()] = this->ACounter;
    //         inputC.push_back(this->ACounter);
    //         this->ACounter++;
    //     }
    //
    //     std::vector<int> maskTruncatedC;
    //     for (int i = 0; i < inputC.size(); i++)
    //     {
    //         maskTruncatedC.push_back(MCounter);
    //         //绑定M和实际的轮输入X
    //         MaskIdxtoInputCIdx[inputC[i]] = maskTruncatedC[i];
    //         MCounter++;
    //     }
    //     this->truncatedDifferentialCharacteristic.push_back(maskTruncatedC);
    //     //这里只考虑M和X、Y的关系
    //     TruncatedDiffMILPcons::outMtoIn(this->modelPath, inputC, inputTruncatedC, maskTruncatedC);
    //     this->differentialCharacteristic.push_back(inputC); //输出对齐的时候要注意了
    //
    //     //第一轮实现 生成三个约束？
    //     // DiffInGenModel(inputTruncatedC, inputC, 0);
    // }


    //直观的感觉是中间这些过程不用改，但是要理清楚输出差分和输入差分的约束是怎么得到的，不对，要改名字，要把输出对应的改成Bxx，那这样的话，改的地方还挺多的
    bool functionCallFlag; //处理每个元素
    for (int i = 0; i < procedureH->getBlock().size(); ++i)
    {
        functionCallFlag = false;
        ThreeAddressNodePtr ele = procedureH->getBlock().at(i);

        if (ele->getOp() == ASTNode::XOR)
        {
            if (ele->getLhs()->getNodeName().find(keyId) != std::string::npos or ele->getRhs()->getNodeName().
                find(keyId) != std::string::npos){}
            else if (this->isConstant(ele->getLhs()) or this->isConstant(ele->getRhs())){}
            else
            {
                functionCallFlag = true;
                XORGenModel(ele->getLhs(), ele->getRhs(), ele);
            }
        }
        else if (ele->getOp() == ASTNode::AND or ele->getOp() == ASTNode::OR)
        {
            functionCallFlag = true;
            ANDandORGenModel(ele->getLhs(), ele->getRhs(), ele);
        }
        else if (ele->getOp() == ASTNode::BOXOP)
        {
            if (ele->getLhs()->getNodeName().substr(0, 4) == "sbox")
            {
                sboxFindFlag = true;//标记当前为sbox元素
            }
            else if (ele->getLhs()->getNodeName().substr(0, 4) == "pbox")
            {
                functionCallFlag = true;
                PboxGenModel(ele->getLhs(), ele->getRhs(), ele);
            }
        }
        else if (ele->getOp() == ASTNode::SYMBOLINDEX)
        {
            ThreeAddressNodePtr left = ele->getLhs();
            if (left->getOp() == ASTNode::FFTIMES)
            {
                if (left->getLhs()->getNodeName().substr(0, 5) == "pboxm")
                {
                    functionCallFlag = true;
                    std::vector<ThreeAddressNodePtr> output;
                    int pboxSize = pboxM[left->getLhs()->getNodeName()].size();
                    int outputNum = (int)sqrt(pboxSize);
                    while (outputNum > 0)
                    {
                        //rtn_0-rtn_15?
                        output.push_back(ele);
                        i++;
                        if (i == procedureH->getBlock().size())
                        {
                            i--;
                            break;
                        }
                        else
                        {
                            ele = procedureH->getBlock().at(i);
                            left = ele->getLhs();
                            if (left != nullptr and left->getOp() == ASTNode::FFTIMES and
                                left->getLhs()->getNodeName().substr(0, 5) == "pboxm")
                            {
                                outputNum--;
                                continue;
                            }
                            else
                            {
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
                }
                else
                    assert(false);
            }
        }
        else if (ele->getOp() == ASTNode::TOUINT)
        {
        }
        else if (ele->getOp() == ASTNode::INDEX)
        {
        }
        else if (ele->getOp() == ASTNode::ADD or ele->getOp() == ASTNode::MINUS)
        {
            functionCallFlag = true;
            std::string outputName = ele->getNodeName().substr(0, ele->getNodeName().find_last_of("_"));
            std::vector<ThreeAddressNodePtr> input1, input2, output;
            while (true)
            {
                input1.push_back(ele->getLhs());
                input2.push_back(ele->getRhs());
                output.push_back(ele);
                i++;
                if (i == procedureH->getBlock().size())
                {
                    i--;
                    break;
                }
                ele = procedureH->getBlock().at(i);
                std::string aaa = ele->getNodeName().substr(0, outputName.size());

                if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size())
                    == outputName)
                    continue;
                else
                {
                    i--;
                    break;
                }
            }
            AddGenModel(input1, input2, output);
        }
        else
            assert(false);

        if (!functionCallFlag)
        {
            //只有在左子节点是数组，并且当前节点执行的是符号索引操作时，才会进入逻辑。
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX)
            {
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                for (const auto& pair : this->tanNameMxIndex)
                {
                    if (finderName == pair.first)
                        this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
            else
            {
                for (const auto& pair : this->tanNameMxIndex)
                {
                    if (ele->getLhs() != nullptr)
                        if (ele->getLhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                    if (ele->getRhs() != nullptr)
                        if (ele->getRhs()->getNodeName() == pair.first)
                            this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
        }
        else
            functionCallFlag = false;

        if (this->sboxFindFlag)
        {
            this->sboxFindFlag = false;
            for (const auto& name : this->tanNameMxIndex)
            {
                if (name.first == ele->getNodeName())//nodename对应的是sbox，对应的是sbox的输入？
                {
                    this->sboxIndexSave.push_back(name.second);//存的是每轮sbox的输入？
                    currRoundSboxIndex.push_back(name.second);
                }
            }
        }
    }

    //3-17 大修改：
    //sbox这里的Index对应的输入是没问题的，得到的是每轮对应的sbox的输入的Aidx
    //问题是怎么让T和M可以对应，M如果不用更改的话，重点就是T，M应该还是要改的
    //如果约束的顺序没有变化的话，可以在这里补充约束？
    //原来创建新的输入输出差分的地方不改变，M与x和y的关系都不改变，但是再最后建立T和M和x的约束

    this->roundSboxIndexSave.push_back(currRoundSboxIndex);
    //那就再最后补充约束，让每轮的T只和sbox相关的M和X建立约束 ，那输入那里的要记录下M和X对应关系？
    //什么关系呢 就是Mi-j和实际输入到sbox的Ak-z的对应关系，用一个map就好了
    //根据sbox的Idx找到对应的M的Idx
    std::vector<int> maskTruncatedC;
    for (int i=0;i<currRoundSboxIndex.size();i++)
    {
        maskTruncatedC.push_back(MaskIdxtoInputCIdx[currRoundSboxIndex[i]]);
    }
    int currentTCounter=this->TCounter;
    std::vector<int> tTruncatedC; //t表示m和inputTruncatedC的关系
    for (int i = 0; i < currRoundSboxIndex.size(); i++)
    {
        tTruncatedC.push_back(TCounter);
        TCounter++;
    }
    TruncatedDiffMILPcons::TMtoIn(this->modelPath, currRoundSboxIndex, tTruncatedC, maskTruncatedC);


    //最后就是轮约束
    //我知道了，如果T开始为1，那么就是第一轮，否则就不是
    //|| (currentTCounter>1&&roundCounter==1)
    if (currentTCounter==1)
    {
        TruncatedDiffMILPcons::Tgt1(this->modelPath, tTruncatedC);
        // TruncatedDiffMILPcons::Mtruncated(this->modelPath, maskTruncatedC,maskTruncatedC.size()-1);
    }
    else
    {
        TruncatedDiffMILPcons::Mgt1(this->modelPath, maskTruncatedC);
        // TruncatedDiffMILPcons::Mtruncated(this->modelPath, maskTruncatedC,maskTruncatedC.size()-3);
    }
    // TruncatedDiffMILPcons::Tgt1(this->modelPath, tTruncatedC);

    //rtn0-rtn15  B1-B16 原来的时候因为只有A计数器，所以只要记录数值就可以了
    for (const auto& rtn : procedureH->getReturns())
    {
        for (const auto& pair : this->tanNameMxIndex)
        {
            if (rtn->getNodeName() == pair.first)
            {
                this->rtnMxIndex[pair.first] = pair.second; //好像没有用到欸，作用是什么？
                this->rtnIdxSave.push_back(pair.second); //这里存的是输出的idx
            }
        }
    }

    std::vector<int> outputC; //输出的idx存到了this->rtnIdxSave
    for (int& i : this->rtnIdxSave)
    {
        outputC.push_back(i);
    }
    this->differentialCharacteristic.push_back(outputC);

    //3-17那刚好这个也不用改了
    //如果是当前的最后一轮的话，进行截断输出差分和M的约束，没关系，这里只是约束的输出和M，跟T没关系
    //outputC为y，需要一个额外的inputC，需要
    if (roundCounter == 1 )
    {
        std::vector<int> inputC; //下一轮的输入差分
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
        {
            //下一轮的输入差分
            inputC.push_back(this->ACounter);
            this->ACounter++;
        }

        //只需要M>=1和mxy 这两个约束
        DiffInGenModel(outputC, inputC, -1);
    }

}

//Todo:截断差分输入输出建模  r表示当前是否为第一轮
void TruncatedDiffSWMILP::DiffInGenModel(const std::vector<int>& inputTruncatedC, const std::vector<int>& inputC,
                                         const int& currentRound)
{
    //如果是最后一轮也没必要有T了
    std::vector<int> maskTruncatedC;
    for (int i = 0; i < inputTruncatedC.size(); i++)
    {
        maskTruncatedC.push_back(MCounter);
        MCounter++;
    }
    this->truncatedDifferentialCharacteristic.push_back(maskTruncatedC);

    //最后一轮的output不考虑
    if (currentRound > -1)
    {
        std::vector<int> tTruncatedC; //t表示m和inputTruncatedC的关系
        for (int i = 0; i < inputTruncatedC.size(); i++)
        {
            tTruncatedC.push_back(TCounter);
            TCounter++;
        }
        //T =[M+X=2]
        if (currentRound == 0 or currentRound == 1) TruncatedDiffMILPcons::TMtoIn(
            this->modelPath, inputC, tTruncatedC, maskTruncatedC);
        //求和第一轮的T大于1
        if (currentRound == 0) TruncatedDiffMILPcons::Tgt1(this->modelPath, tTruncatedC);
    }
    //注意加上TruncatedDiffMILPcons::
    TruncatedDiffMILPcons::outMtoIn(this->modelPath, inputC, inputTruncatedC, maskTruncatedC);
    //求和每轮的M大于1  第一轮不需要 从第二轮开始;最后一轮也需要
    if (currentRound == 1 or currentRound == -1) TruncatedDiffMILPcons::Mgt1(this->modelPath, maskTruncatedC);
}

void TruncatedDiffSWMILP::XORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right,
                                      const ThreeAddressNodePtr& result)
{
    int inputIdx1 = 0, inputIdx2 = 0;
    for (const auto& pair : tanNameMxIndex)
    {
        if (pair.first == left->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == right->getNodeName())
            inputIdx2 = pair.second;
    }
    std::vector<int> inputIdx = {inputIdx1, inputIdx2};
    for (auto item : inputIdx)
    {
        if (item == 0)
        {
            if (!this->rtnIdxSave.empty())
            {
                item = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = item;
            }
            else
            {
                item = this->ACounter;
                this->tanNameMxIndex[left->getNodeName()] = item;
                this->ACounter++;
            }
        }
    }
    int outputIdx = ACounter;
    tanNameMxIndex[result->getNodeName()] = outputIdx;
    ACounter++;
    switch (this->xorConSel)
    {
    case 1:
        TruncatedDiffMILPcons::wXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, dCounter);
        break;
    case 2:
        TruncatedDiffMILPcons::wXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
        break;
    default:
        TruncatedDiffMILPcons::wXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, dCounter);
    }
}

void TruncatedDiffSWMILP::ANDandORGenModel(const ThreeAddressNodePtr& left, const ThreeAddressNodePtr& right,
                                           const ThreeAddressNodePtr& result)
{
    int inputIdx1 = 0, inputIdx2 = 0;
    for (const auto& pair : tanNameMxIndex)
    {
        if (pair.first == left->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == right->getNodeName())
            inputIdx2 = pair.second;
    }
    std::vector<int> inputIdx = {inputIdx1, inputIdx2};
    for (auto item : inputIdx)
    {
        if (item == 0)
        {
            if (!this->rtnIdxSave.empty())
            {
                item = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[left->getNodeName()] = item;
            }
            else
            {
                item = this->ACounter;
                this->tanNameMxIndex[left->getNodeName()] = item;
                this->ACounter++;
            }
        }
    }
    int outputIdx = ACounter;
    tanNameMxIndex[result->getNodeName()] = outputIdx;
    ACounter++;
    TruncatedDiffMILPcons::wAndOrC(this->modelPath, inputIdx1, inputIdx2, outputIdx);
}


void TruncatedDiffSWMILP::PboxGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input,
                                       const ThreeAddressNodePtr& output)
{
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


void TruncatedDiffSWMILP::linearPermuteGenModel(const ThreeAddressNodePtr& pbox, const ThreeAddressNodePtr& input,
                                                const vector<ThreeAddressNodePtr>& output)
{
    std::vector<int> inputIdx;
    std::vector<ThreeAddressNodePtr> inputTAN;
    if (input->getOp() == ASTNode::BOXINDEX)
    {
        ThreeAddressNodePtr left = input;
        while (left->getOp() == ASTNode::BOXINDEX)
        {
            inputTAN.push_back(left->getLhs());
            left = left->getRhs();
        }
        inputTAN.push_back(left);
    }
    else
        assert(false);
//线性层输入，没有的话就A++，那么这个A有绑定什么吗？   这里的nodename 对应的是n_input吧，还是sbox？
    for (auto& i : inputTAN)
    {
        bool iFlag = false;
        for (const auto& pair : tanNameMxIndex)
        {
            if (pair.first == i->getNodeName())
            {
                inputIdx.push_back(pair.second);
                iFlag = true;
            }
        }
        if (!iFlag)
        {
            inputIdx.push_back(ACounter);
            tanNameMxIndex[i->getNodeName()] = ACounter;
            ACounter++;//
        }
    }
//给输出创建ACounter++ 绑定的是谁？sbox吗？，感觉是rtn？
    std::vector<int> outputIdx;
    for (const auto& i : output)
    {
        outputIdx.push_back(ACounter);
        tanNameMxIndex[i->getNodeName()] = ACounter;
        ACounter++;
    }
    if (this->cipherName == "MIBS_word_wise")
        this->branchNumMin[pbox->getNodeName()] = 5;
    switch (this->linearConSel)
    {
    case 1:
        TruncatedDiffMILPcons::wLinearC1(this->modelPath, inputIdx, outputIdx, dCounter,
                                         branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
        break;
    case 2:
        TruncatedDiffMILPcons::wLinearC2(this->modelPath, inputIdx, outputIdx, dCounter,
                                         branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
        break;
    default:
        TruncatedDiffMILPcons::wLinearC1(this->modelPath, inputIdx, outputIdx, dCounter,
                                         branchNumMin[pbox->getNodeName()], branchNumMax[pbox->getNodeName()]);
    }
}

void TruncatedDiffSWMILP::AddGenModel(vector<ThreeAddressNodePtr>& input1, vector<ThreeAddressNodePtr>& input2,
                                      const vector<ThreeAddressNodePtr>& output)
{
    std::vector<int> inputIdx1, inputIdx2;
    for (auto in : input1)
    {
        if (tanNameMxIndex.count(in->getNodeName()) != 0)
        {
            inputIdx1.push_back(tanNameMxIndex.find(in->getNodeName())->second);
        }
        else if (!rtnIdxSave.empty())
        {
            tanNameMxIndex[in->getNodeName()] = rtnIdxSave.front();
            inputIdx1.push_back(rtnIdxSave.front());
            rtnIdxSave.erase(rtnIdxSave.cbegin());
        }
        else
        {
            tanNameMxIndex[in->getNodeName()] = ACounter;
            inputIdx1.push_back(ACounter);
            ACounter++;
        }
    }
    for (auto in : input2)
    {
        if (tanNameMxIndex.count(in->getNodeName()) != 0)
        {
            inputIdx2.push_back(tanNameMxIndex.find(in->getNodeName())->second);
        }
        else if (!rtnIdxSave.empty())
        {
            tanNameMxIndex[in->getNodeName()] = rtnIdxSave.front();
            inputIdx2.push_back(rtnIdxSave.front());
            rtnIdxSave.erase(rtnIdxSave.cbegin());
        }
        else
        {
            tanNameMxIndex[in->getNodeName()] = ACounter;
            inputIdx2.push_back(ACounter);
            ACounter++;
        }
    }

    std::vector<int> outputIdx;
    for (const auto& ele : output)
    {
        tanNameMxIndex[ele->getNodeName()] = ACounter;
        outputIdx.push_back(ACounter);
        ACounter++;
    }

    for (int i = 0; i < inputIdx1.size(); ++i)
    {
        switch (xorConSel)
        {
        case 1:
            TruncatedDiffMILPcons::wXorC1(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter);
            break;
        case 2:
            TruncatedDiffMILPcons::wXorC2(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i]);
            break;
        default:
            TruncatedDiffMILPcons::wXorC1(this->modelPath, inputIdx1[i], inputIdx2[i], outputIdx[i], dCounter);
        }
    }
}


bool TruncatedDiffSWMILP::isConstant(ThreeAddressNodePtr threeAddressNodePtr)
{
    ThreeAddressNodePtr left = threeAddressNodePtr->getLhs();
    ThreeAddressNodePtr right = threeAddressNodePtr->getRhs();

    if (threeAddressNodePtr->getNodeType() == UINT)
        return true;
    else if (threeAddressNodePtr->getNodeName() == this->roundID)
        return true;
    else if (left == nullptr and right == nullptr)
        return false;
    else if (left != nullptr and right != nullptr)
    {
        if (left->getNodeType() == UINT and right->getNodeType() == UINT)
            return true;
        else if (left->getNodeType() == UINT and right->getNodeName() == roundID)
            return true;
        else if (right->getNodeType() == UINT and left->getNodeName() == roundID)
            return true;
        else
            return false;
    }
    else if (left != nullptr and right == nullptr)
    {
        if (left->getNodeType() == UINT)
            return true;
        if (left->getNodeName() == this->roundID)
            return true;
        else if (isConstant(left))
            return true;
        else
            return false;
    }
    else if (left == nullptr and right != nullptr)
    {
        if (right->getNodeType() == UINT)
            return true;
        if (right->getNodeName() == this->roundID)
            return true;
        else if (isConstant(right))
            return true;
        else
            return false;
    }
    else
        assert(false);
}
