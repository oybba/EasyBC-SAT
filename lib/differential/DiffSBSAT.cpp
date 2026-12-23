//
// Created by ROG on 2024/11/25.
//


#include "differential/DiffSATcons.h"
#include "differential/DiffSBSAT.h"
#include <iomanip>
#include <queue>


extern std::map<std::string, std::vector<int>> allBox;
extern std::map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern std::map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;



DiffSBSAT::DiffSBSAT(std::vector<ProcedureHPtr> procedureHs, std::string target, std::string mode, int redMode)
        : procedureHs(std::move(procedureHs)), target(move(target)), mode(move(mode)), redMode(redMode) {
    this->Box = allBox;
    this->cipherName = ::cipherName;
}


void DiffSBSAT::MGR() {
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

    for (int i = this->startRound; i <= this->endRound; ++i) {
        if (this->securityFlag)
            break;

        this->currentRound = i;

        std::cout << "\n **************** CURRENT MAX ROUOND : " << this->currentRound << "  **************** \n" << std::endl;
        // this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_model.cnf";
        //this->resultsPath = this->pathPrefix + "results/" + this->pathSuffix + std::to_string(this->currentRound) + "_round_results.txt";
        //system(("touch " + this->modelPath).c_str());
        //system(("touch " + this->resultsPath).c_str());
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


            if (hasFractionalWeights()) {
                solver_split(false);
            } else if (this->solverch == "maxsat") {
                solver_maxsat();
            } else if (this->solverch == "unsat") {
                solver_unsat();
            } else if (this->solverch == "bs") {
                solver_BS();
            } else if (this->solverch == "incre") {
                solver_incre();
            } else if (this->solverch == "incre_bs") {
                solver_incre_bs();
            } else {
                //solver();
                solver_para();
            }


            endTime = clock();
            //end_time = time(NULL);
            double clockTime = (double)(endTime - startTime) / CLOCKS_PER_SEC;
            //double timeTime = difftime( end_time, star_time);
            finalTotalRoundClockTime.push_back(clockTime);
            finalTotalRoundTimeTime.push_back(timeTime);

            if (this->mode == "AS") {
                if (this->solverch == "unsat") {
                    this->finalResults.push_back(activesbox < 0 ? 0 :activesbox + 1);
                } else {
                    this->finalResults.push_back(activesbox);
                }

                this->finalClockTime.push_back(clockTime);
                this->finalTimeTime.push_back(timeTime);
            }

            if (this->mode == "DC") {
                if (!hasFractionalWeights() && this->solverch == "unsat") {
                    this->finalResults.push_back(countProbability < 0 ? 0 :countProbability + 1);
                } else {
                    this->finalResults.push_back(countProbability);
                }

                this->finalClockTime.push_back(clockTime);
                this->finalTimeTime.push_back(timeTime);
            }


        }

        else if (this->target == "evaluation") {
            if (hasFractionalWeights())
                solver_split(true);
            else
                evaluation();
        }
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
                    fResults << "\tObj : " << (hasFractionalWeights() ? formatWeight(this->finalResults[j]) : std::to_string(this->finalResults[j])) << "\n";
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

        this->AtoSbox.clear();
        this->clauseCounter = 0;
        this->auxiliary_var_u.clear();
        //this->activesbox++;

        this->dp_weight.clear();
        this->dp_weight_value.clear();
        //this->countProbability++;

        //递减
        if (this->mode == "AS") {
            if (this->solverch == "unsat") {
                activesbox = activesbox < 0 ? 0 :activesbox + 1;
                activesbox += sboxRoundNum;
            }
            /*if (this->solverch == "bs") {
                as_high = sboxRoundNum + activesbox;
            }*/
        }

        if (this->mode == "DC") {
            if (!hasFractionalWeights() && this->solverch == "unsat") {
                countProbability = countProbability < 0 ? 0 :countProbability + 1;
                countProbability += sboxRoundNum;
            }
        }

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

    if (target == "cryptanalysis") {
        std::cout << "\n ***************** FINAL RESULTS ***************** " << std::endl;
        for (int i = 0; i < this->finalResults.size(); ++i) {
            std::cout << "Results Of " << i + 1 << " Rounds : " << std::endl;
            std::cout << "\tObj : " << (hasFractionalWeights() ? formatWeight(this->finalResults[i]) : std::to_string(this->finalResults[i])) << std::endl;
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


void DiffSBSAT::cryptanalysis() {
    programGenModel();

}


void DiffSBSAT::evaluation() {
    if (this->evaluationSize == 0)
        this->evaluationSize = this->blockSize;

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

void DiffSBSAT::solver_incre() {


    auto start_time = std::chrono::high_resolution_clock::now();




    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                      "_round_model_" + std::to_string(this->activesbox) + ".cnf";
    system(("touch " + this->modelPath).c_str());
    system(("rm " + this->modelPath).c_str());

    cryptanalysis();

    int n;
    int num = 0;
    vector<int> n_bool;
    std::vector<vector<int> > auxiliary_var_u_n;
    if (this->mode == "AS") {
        num = activesbox;
        n = AtoSbox.size();
        for (int i = 0; i < AtoSbox.size() ; i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < AtoSbox.size() ; j++) {
                auxiliary_var_u[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(), AtoSbox.size(),
                                        clauseCounter);

        //编码基数n，将基数n视为变量
        for (int i = 0; i < AtoSbox.size(); ++i) {
            n_bool.push_back(xCounter);
            xCounter++;
        }
        for (int i = 0; i < AtoSbox.size() ; i++) {
            auxiliary_var_u_n.push_back(vector<int>());
            for (int j = 0; j < AtoSbox.size() ; j++) {
                auxiliary_var_u_n[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, n_bool, auxiliary_var_u_n, AtoSbox.size(), AtoSbox.size(),
                                        clauseCounter);

        std::ofstream scons(this->modelPath, std::ios::app);

        for (int i = 0; i < AtoSbox.size(); i++) {
            scons << "-" << auxiliary_var_u[AtoSbox.size() - 1][i] << " " << auxiliary_var_u_n[AtoSbox.size() - 1][i] <<
                    " 0\n";
            clauseCounter++;
        }
        /*scons << "-" << AtoSbox[AtoSbox.size() - 1] << " " << n_bool[AtoSbox.size() - 1] <<
                    " 0\n";
        clauseCounter++;*/

        scons.close();
    }
    if (this->mode == "DC") {
        num = countProbability;
        n = dp_weight.size();
        for (int i = 0; i < dp_weight.size() ; i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < dp_weight.size() ; j++) {
                auxiliary_var_u[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(), dp_weight.size(),
                                        clauseCounter);

        //编码基数n，将基数n视为变量
        for (int i = 0; i < dp_weight.size(); ++i) {
            n_bool.push_back(xCounter);
            xCounter++;
        }
        for (int i = 0; i < dp_weight.size() ; i++) {
            auxiliary_var_u_n.push_back(vector<int>());
            for (int j = 0; j < dp_weight.size() ; j++) {
                auxiliary_var_u_n[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, n_bool, auxiliary_var_u_n, dp_weight.size(), dp_weight.size(),
                                        clauseCounter);

        std::ofstream scons(this->modelPath, std::ios::app);

        for (int i = 0; i < dp_weight.size(); i++) {
            scons << "-" << auxiliary_var_u[dp_weight.size() - 1][i] << " " << auxiliary_var_u_n[dp_weight.size() - 1][i] <<
                    " 0\n";
            clauseCounter++;
        }
        /*scons << "-" << AtoSbox[AtoSbox.size() - 1] << " " << n_bool[AtoSbox.size() - 1] <<
                    " 0\n";
        clauseCounter++;*/

        scons.close();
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
            target << "p cnf " << xCounter - 1 << " " << clauseCounter + this->differentialCharacteristic.size()-1 << "\n";
            // for (int i = 0; i < this->blockSize; ++i) {
            //     if (i != this->blockSize - 1) {
            //         target << i + 1 << " ";
            //     }
            // }
            // target << this->blockSize << " 0\n";
            for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                    if (k != this->differentialCharacteristic[j].size() - 1)
                        target << std::to_string(this->differentialCharacteristic[j][k]) << " ";
                    else
                        target  << std::to_string(this->differentialCharacteristic[j][k]);
                }
                target << " 0\n";
            }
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


    for (int i = 0;i < n - num; i++) {
        solver.assume(-n_bool[i]);
    }
    //std::cout << solver.solve() << std::endl;
    /*for (int i = 0;i < AtoSbox.size(); i++) {
        std::cout << solver.val(auxiliary_var_u_n[AtoSbox.size()-1][i]) << std::endl;
    }*/
    while (solver.solve() != 10) {
        for (int i = 0;i < n; i++) {
            if (i <= num ) {
                solver.assume(n_bool[i]);
            }else
                solver.assume(-n_bool[i]);
        }
        num++;
    }

    if (this->mode == "AS") {
        activesbox = num;
    } else if (this->mode == "DC") {
        countProbability = num;
    }



    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;

}


void DiffSBSAT::solver_incre_bs() {

    auto start_time = std::chrono::high_resolution_clock::now();


    this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                      "_round_model_" + std::to_string(this->activesbox) + ".cnf";
    system(("touch " + this->modelPath).c_str());
    system(("rm " + this->modelPath).c_str());

    cryptanalysis();

    if (currentRound == 1) {

        if (this->mode == "AS")
            sboxRoundNum = AtoSbox.size();

        if (this->mode == "DC")
            sboxRoundNum = dp_weight.size();
    }


    vector<int> n_bool;
    std::vector<vector<int> > auxiliary_var_u_n;
    if (this->mode == "AS") {
        for (int i = 0; i < AtoSbox.size(); i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < AtoSbox.size(); j++) {
                auxiliary_var_u[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(),
                                              AtoSbox.size(),
                                              clauseCounter);

        //编码基数n，将基数n视为变量
        for (int i = 0; i < AtoSbox.size(); ++i) {
            n_bool.push_back(xCounter);
            xCounter++;
        }
        for (int i = 0; i < AtoSbox.size(); i++) {
            auxiliary_var_u_n.push_back(vector<int>());
            for (int j = 0; j < AtoSbox.size(); j++) {
                auxiliary_var_u_n[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding_incre(this->modelPath, n_bool, auxiliary_var_u_n, AtoSbox.size(),
                                              AtoSbox.size(),
                                              clauseCounter);

        std::ofstream scons(this->modelPath, std::ios::app);

        for (int i = 0; i < AtoSbox.size(); i++) {
            scons << "-" << auxiliary_var_u[AtoSbox.size() - 1][i] << " " << auxiliary_var_u_n[AtoSbox.size() - 1][
                        i] <<
                    " 0\n";
            clauseCounter++;
        }
        /*scons << "-" << AtoSbox[AtoSbox.size() - 1] << " " << n_bool[AtoSbox.size() - 1] <<
                    " 0\n";
        clauseCounter++;*/

        scons.close();
    }
    if (this->mode == "DC") {
        for (int i = 0; i < dp_weight.size() - 1; i++) {
            auxiliary_var_u.push_back(vector<int>());
            for (int j = 0; j < countProbability; j++) {
                auxiliary_var_u[i].push_back(xCounter);
                xCounter++;
            }
        }
        DiffSATcons::SequentialEncoding(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(),
                                        countProbability,
                                        clauseCounter);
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
            target << "p cnf " << xCounter - 1 << " " << clauseCounter + 1 << "\n";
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

    if (this->mode == "AS") {
        as_low = activesbox;
        as_high = activesbox + sboxRoundNum;
    }

    if (this->mode == "DC") {
        as_low = countProbability;
        as_high = countProbability + sboxRoundNum;
    }
    while (as_low <= as_high) {
        int as_mid = as_low + (as_high - as_low) / 2;

        for (int i = 0; i < n_bool.size(); ++i) {
            if (i < as_mid ) {
                solver.assume(n_bool[i]);
            }else
                solver.assume(-n_bool[i]);
        }

        int state = solver.solve();

        if (state == 20) {
            as_low = as_mid + 1 ;
        }else if (state == 10) {
            if (this->mode == "AS")
                activesbox = as_mid;
            if (this->mode == "DC")
                countProbability = as_mid;

            as_high = as_mid - 1 ;
        }
    }



    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;

}


void DiffSBSAT::solver_para(){
    bool flagsat = false;
    //time_t star_time = 0, end_time;
    //star_time = time(NULL);

    auto start_time = std::chrono::high_resolution_clock::now();
    while (!flagsat) {

        //time_t stime = 0,etime;
        //stime = time(NULL);
        auto s_time = std::chrono::high_resolution_clock::now();

        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(this->activesbox) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        if (this->mode == "AS") {
            for (int i = 0; i < AtoSbox.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < activesbox; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(), activesbox,
                                            clauseCounter);
        }
        if (this->mode == "DC") {
            for (int i = 0; i < dp_weight.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < countProbability; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(),
                                            countProbability, clauseCounter);



        }

        if (this->speedup2) {
            if (this->mode == "AS") {

                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundACounters[i].size();
                     e2 = AtoSbox.size() - num;

                     int m = activesbox - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         AtoSbox,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundACounters[i].size();

                     int e1 = prefixNum;
                     int m = activesbox - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         AtoSbox,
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
                 int n = this->AtoSbox.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundACounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundACounters[roundIndex].size();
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
                             AtoSbox,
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
            else if (this->mode == "DC") {
                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundPCounters[i].size();
                     e2 = dp_weight.size() - num;

                     int m = countProbability - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundPCounters[i].size();

                     int e1 = prefixNum;
                     int m = countProbability - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e1,
                         m,
                         countProbability,
                         clauseCounter
                     );
                 }

                 // ----------------------------
                 // Case2:
                 // sum_{e1}^{e2-1} x_i <= m
                 //
                 // 左边排除若干轮，右边也排除若干轮，
                 // 中间区间最多只能有：
                 // countProbability - leftBound - rightBound
                 // 个 active S-box
                 // ----------------------------
                 int n = this->dp_weight.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundPCounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundPCounters[roundIndex].size();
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

                         int m = countProbability - leftBound - rightBound;

                         DiffSATcons::BoundingConditionCase2(
                             this->modelPath,
                             dp_weight,
                             auxiliary_var_u,
                             e1,
                             e2,
                             m,
                             countProbability,
                             clauseCounter
                         );
                     }
                }
            }
        }

        //边界条件
        // if (this->speedup2) {
        //     PB2CNF pb2cnf;
        //     vector<int64_t> weights;
        //     vector<int32_t> literals;
        //     vector<vector<int32_t> > formula;
        //     if (this->mode == "AS") {
        //         std::ofstream target(this->modelPath, std::ios::app);
        //         // // 第一组约束
        //         // for (int i = 0; i < this->finalResults.size(); ++i) {
        //         //     // 从后向前生成约束
        //         //     for (int j = this->currentRound - i-1; j < this->currentRound; ++j) {
        //         //         // 处理每轮的A计数器
        //         //         for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
        //         //             weights.push_back(1);
        //         //             literals.push_back(AtoSbox[allRoundACounters[j][k]]);
        //         //         }
        //         //     }
        //         //     xCounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, xCounter) + 1;
        //         // }
        //         // for (const auto& clause : formula) {
        //         //     for (int32_t lit : clause) target << lit << " ";
        //         //     target << "0\n";
        //         //     clauseCounter++;
        //         // }
        //         // weights.clear();
        //         // literals.clear();
        //         // 第二组约束
        //         for (int i = 0; i < this->finalResults.size(); ++i) {
        //             //todo 为什么j要这样循环啊
        //             for (int j = 0; j < i + 1; ++j) {
        //                 for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
        //                     weights.push_back(1);
        //                     literals.push_back(AtoSbox[allRoundACounters[j][k]]);
        //                 }
        //             }
        //             xCounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, xCounter) + 1;
        //         }
        //         for (const auto& clause : formula) {
        //             for (int32_t lit : clause) target << lit << " ";
        //             target << "0\n";
        //             clauseCounter++;
        //         }
        //         weights.clear();
        //         literals.clear();
        //         target.close();
        //     }
        // }
        //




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
                target << "p cnf " << xCounter - 1 << " " << clauseCounter + this->differentialCharacteristic.size()-1 << "\n";
                // for (int i = 0; i < this->blockSize; ++i) {
                //     if (i != this->blockSize - 1) {
                //         target << i + 1 << " ";
                //     }
                // }
                // target << this->blockSize << " 0\n";
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << std::to_string(this->differentialCharacteristic[j][k]) << " ";
                        else
                            target  << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    target << " 0\n";
                }
                target << model;
                target.close();
            }
        }



        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "-" + std::to_string(activesbox) +
                                 "-solution.out";
        std::string command = "/usr/local/bin/kissat --time=86400 " + this->modelPath + " > " + rasolution;


        //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());
        //mallob
        system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 " + " > " + rasolution).c_str());

        //glucose-syrup
        //system(("/usr/local/bin/glucose-syrup -nthreads=16 " + this->modelPath + " > " + rasolution).c_str());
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


        //etime = time(NULL);
        auto e_time = std::chrono::high_resolution_clock::now();
        auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
        double tTime = (double) dur / 1000;
        //double ttTime = difftime( etime, stime);

        if (satresult.length() == 0 && unsatresult.length() > 0) {
            flagsat = false;

            this->roundUnsatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();

            this->AtoSbox.clear();
            this->clauseCounter = 0;
            this->auxiliary_var_u.clear();
            activesbox++;

            this->dp_weight.clear();
            countProbability++;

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
    //end_time = time(NULL);
    //this->timeTime = difftime( end_time, star_time);
}

void DiffSBSAT::solver(){
    bool flagsat = false;
    //time_t star_time = 0, end_time;
    //star_time = time(NULL);

    auto start_time = std::chrono::high_resolution_clock::now();
    while (!flagsat) {

        //time_t stime = 0,etime;
        //stime = time(NULL);
        auto s_time = std::chrono::high_resolution_clock::now();

        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(this->activesbox) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        if (this->mode == "AS") {
            for (int i = 0; i < AtoSbox.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < activesbox; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(), activesbox,
                                            clauseCounter);
        }
        if (this->mode == "DC") {
            for (int i = 0; i < dp_weight.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < countProbability; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(),
                                            countProbability, clauseCounter);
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
                target << "p cnf " << xCounter - 1 << " " << clauseCounter + this->differentialCharacteristic.size()-1 << "\n";
                // for (int i = 0; i < this->blockSize; ++i) {
                //     if (i != this->blockSize - 1) {
                //         target << i + 1 << " ";
                //     }
                // }
                // target << this->blockSize << " 0\n";
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << std::to_string(this->differentialCharacteristic[j][k]) << " ";
                        else
                            target  << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    target << " 0\n";
                }
                target << model;
                target.close();
            }
        }



        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "-" + std::to_string(activesbox) +
                                 "-solution.out";
        std::string command = "/usr/local/bin/kissat --time=86400 " + this->modelPath + " > " + rasolution;


        system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());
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


        //etime = time(NULL);
        auto e_time = std::chrono::high_resolution_clock::now();
        auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
        double tTime = (double) dur / 1000;
        //double ttTime = difftime( etime, stime);

        if (satresult.length() == 0 && unsatresult.length() > 0) {
            flagsat = false;

            this->roundUnsatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();

            this->AtoSbox.clear();
            this->clauseCounter = 0;
            this->auxiliary_var_u.clear();
            activesbox++;

            this->dp_weight.clear();
            countProbability++;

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
    //end_time = time(NULL);
    //this->timeTime = difftime( end_time, star_time);
}

void DiffSBSAT::solver_BS() {
    if (currentRound == 1) {
        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(this->mode == "AS" ? this->activesbox : this->countProbability) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        if (this->mode == "AS")
            sboxRoundNum = AtoSbox.size();

        if (this->mode == "DC")
            sboxRoundNum = dp_weight.size();

        this->tanNameMxIndex.clear();
        this->rtnMxIndex.clear();
        this->rtnIdxSave.clear();

        this->AtoSbox.clear();
        this->dp_weight.clear();
        this->clauseCounter = 0;


        this->xCounter = 1;
        this->ACounter = 1;

    }

    if (this->mode == "AS") {
        as_low = activesbox;
        as_high = activesbox + sboxRoundNum;
    }

    if (this->mode == "DC") {
        as_low = countProbability;
        as_high = countProbability + sboxRoundNum;
    }

    auto start_time = std::chrono::high_resolution_clock::now();

    while (as_low <= as_high) {

        auto s_time = std::chrono::high_resolution_clock::now();

        int as_mid = as_low + (as_high - as_low) / 2;

        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(as_mid) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();

        if (this->mode == "AS") {
            for (int i = 0; i < AtoSbox.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < as_mid; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(), as_mid,
                                            clauseCounter);
        }

        if (this->mode == "DC") {
            for (int i = 0; i < dp_weight.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < as_mid; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(),
                                            as_mid, clauseCounter);
        }

        if (this->speedup2) {
            if (this->mode == "AS") {

                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundACounters[i].size();
                     e2 = AtoSbox.size() - num;

                     int m = as_mid - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         AtoSbox,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundACounters[i].size();

                     int e1 = prefixNum;
                     int m = as_mid - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         AtoSbox,
                         auxiliary_var_u,
                         e1,
                         m,
                         as_mid,
                         clauseCounter
                     );
                 }

                 // ----------------------------
                 // Case2:
                 // sum_{e1}^{e2-1} x_i <= m
                 //
                 // 左边排除若干轮，右边也排除若干轮，
                 // 中间区间最多只能有：
                 // as_mid - leftBound - rightBound
                 // 个 active S-box
                 // ----------------------------
                 int n = this->AtoSbox.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundACounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundACounters[roundIndex].size();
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

                         int m = as_mid - leftBound - rightBound;

                         DiffSATcons::BoundingConditionCase2(
                             this->modelPath,
                             AtoSbox,
                             auxiliary_var_u,
                             e1,
                             e2,
                             m,
                             as_mid,
                             clauseCounter
                         );
                     }
                }
            }
            else if (this->mode == "DC") {
                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundPCounters[i].size();
                     e2 = dp_weight.size() - num;

                     int m = as_mid - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundPCounters[i].size();

                     int e1 = prefixNum;
                     int m = as_mid - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e1,
                         m,
                         as_mid,
                         clauseCounter
                     );
                 }

                 // ----------------------------
                 // Case2:
                 // sum_{e1}^{e2-1} x_i <= m
                 //
                 // 左边排除若干轮，右边也排除若干轮，
                 // 中间区间最多只能有：
                 // as_mid - leftBound - rightBound
                 // 个 active S-box
                 // ----------------------------
                 int n = this->dp_weight.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundPCounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundPCounters[roundIndex].size();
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

                         int m = as_mid - leftBound - rightBound;

                         DiffSATcons::BoundingConditionCase2(
                             this->modelPath,
                             dp_weight,
                             auxiliary_var_u,
                             e1,
                             e2,
                             m,
                             as_mid,
                             clauseCounter
                         );
                     }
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
                target << "p cnf " << xCounter - 1 << " " << clauseCounter + this->differentialCharacteristic.size()-1 << "\n";
                // for (int i = 0; i < this->blockSize; ++i) {
                //     if (i != this->blockSize - 1) {
                //         target << i + 1 << " ";
                //     }
                // }
                // target << this->blockSize << " 0\n";
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << std::to_string(this->differentialCharacteristic[j][k]) << " ";
                        else
                            target  << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    target << " 0\n";
                }
                target << model;
                target.close();
            }
        }



        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "_" + std::to_string(as_mid) +
                                 "-solution.out";
        std::string command = "/usr/local/bin/cadical " + this->modelPath + " > " + rasolution;


        //system(("/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution).c_str());

        //mallob
        system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 " + " > " + rasolution).c_str());

        //system(("/usr/local/bin/glucose-syrup -nthreads=16 " + this->modelPath + " > " + rasolution).c_str());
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


        if (satresult.length() == 0 && unsatresult.length() > 0 ) {

            this->roundUnsatTime.push_back(tTime);
            //flagsat = true;
            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();

            this->AtoSbox.clear();
            this->clauseCounter = 0;
            this->auxiliary_var_u.clear();

            //向右搜索
            as_low = as_mid + 1 ;

            this->dp_weight.clear();
            //countProbability++;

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

        } else if (satresult.length() > 0 && unsatresult.length() == 0) {

            this->roundSatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();

            this->AtoSbox.clear();
            this->clauseCounter = 0;
            this->auxiliary_var_u.clear();

            //向左搜索
            if (this->mode == "AS")
                activesbox = as_mid;
            if (this->mode == "DC")
                countProbability = as_mid;

            as_high = as_mid - 1 ;

            this->dp_weight.clear();
            //countProbability++;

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


    }
    this->satTime.push_back(this->roundSatTime);
    this->roundSatTime.clear();

    this->unsatTime.push_back(this->roundUnsatTime);
    this->roundUnsatTime.clear();

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
}

void DiffSBSAT::solver_unsat() {
    bool flagsat = false;

    int num = 0;

    int cardinality ;
    //time_t star_time = 0, end_time;
    //star_time = time(NULL);

    auto start_time = std::chrono::high_resolution_clock::now();

    while (!flagsat) {

        //time_t stime = 0,etime;
        //stime = time(NULL);
        auto s_time = std::chrono::high_resolution_clock::now();

        this->modelPath = this->pathPrefix + "models/" + this->pathSuffix + std::to_string(this->currentRound) +
                          "_round_model_" + std::to_string(this->mode == "AS" ? this->activesbox : this->countProbability) + ".cnf";
        system(("touch " + this->modelPath).c_str());
        system(("rm " + this->modelPath).c_str());

        cryptanalysis();



        if (this->mode == "AS") {
            //从大到小开始搜索
            /*if (num == 0) {
                activesbox = AtoSbox.size();
            }*/


            if (currentRound == 1 && num == 0) {
                activesbox = AtoSbox.size();
                sboxRoundNum = AtoSbox.size();
            }


            cardinality = activesbox;

            for (int i = 0; i < AtoSbox.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < activesbox; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, AtoSbox, auxiliary_var_u, AtoSbox.size(), activesbox,
                                            clauseCounter);
        }
        if (this->mode == "DC") {
            //从大到小开始搜索
            /*if (num == 0) {
                countProbability = dp_weight.size();
            }*/


            if (currentRound == 1 && num == 0) {
                countProbability = dp_weight.size();
                sboxRoundNum = dp_weight.size();
               }

            cardinality = countProbability;


            for (int i = 0; i < dp_weight.size() - 1; i++) {
                auxiliary_var_u.push_back(vector<int>());
                for (int j = 0; j < countProbability; j++) {
                    auxiliary_var_u[i].push_back(xCounter);
                    xCounter++;
                }
            }
            DiffSATcons::SequentialEncoding(this->modelPath, dp_weight, auxiliary_var_u, dp_weight.size(),
                                            countProbability, clauseCounter);
        }

         if (this->speedup2) {
            if (this->mode == "AS") {

                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundACounters[i].size();
                     e2 = AtoSbox.size() - num;

                     int m = activesbox - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         AtoSbox,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundACounters[i].size();

                     int e1 = prefixNum;
                     int m = activesbox - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         AtoSbox,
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
                 int n = this->AtoSbox.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundACounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundACounters[roundIndex].size();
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
                             AtoSbox,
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
            else if (this->mode == "DC") {
                //case1
                 int num = 0;
                 int e2;
                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     // 把第 i 轮的 S-box 数量累加进去
                     num += this->allRoundPCounters[i].size();
                     e2 = dp_weight.size() - num;

                     int m = countProbability - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase1(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e2,
                         m,
                         clauseCounter
                     );
                 }

                 //case3
                 int prefixNum = 0;

                 for (int i = 0; i < this->finalResults.size(); ++i) {
                     prefixNum += this->allRoundPCounters[i].size();

                     int e1 = prefixNum;
                     int m = countProbability - this->finalResults[i];

                     DiffSATcons::BoundingConditionCase3(
                         this->modelPath,
                         dp_weight,
                         auxiliary_var_u,
                         e1,
                         m,
                         countProbability,
                         clauseCounter
                     );
                 }

                 // ----------------------------
                 // Case2:
                 // sum_{e1}^{e2-1} x_i <= m
                 //
                 // 左边排除若干轮，右边也排除若干轮，
                 // 中间区间最多只能有：
                 // countProbability - leftBound - rightBound
                 // 个 active S-box
                 // ----------------------------
                 int n = this->dp_weight.size();
                 int boundNum = this->finalResults.size();
                 std::vector<int> prefixCount(boundNum, 0);
                 std::vector<int> suffixCount(boundNum, 0);

                 int tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     tmp += this->allRoundPCounters[i].size();
                     suffixCount[i] = tmp;
                 }

                 tmp = 0;
                 for (int i = 0; i < boundNum; ++i) {
                     int roundIndex = boundNum- 1 - i;
                     tmp += this->allRoundPCounters[roundIndex].size();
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

                         int m = countProbability - leftBound - rightBound;

                         DiffSATcons::BoundingConditionCase2(
                             this->modelPath,
                             dp_weight,
                             auxiliary_var_u,
                             e1,
                             e2,
                             m,
                             countProbability,
                             clauseCounter
                         );
                     }
                }
            }
        }

        //边界条件
        if (this->speedup2) {
            PB2CNF pb2cnf;
            vector<int64_t> weights;
            vector<int32_t> literals;
            vector<vector<int32_t> > formula;
            if (this->mode == "AS") {
                std::ofstream target(this->modelPath, std::ios::app);
                // // 第一组约束
                // for (int i = 0; i < this->finalResults.size(); ++i) {
                //     // 从后向前生成约束
                //     for (int j = this->currentRound - i-1; j < this->currentRound; ++j) {
                //         // 处理每轮的A计数器
                //         for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                //             weights.push_back(1);
                //             literals.push_back(AtoSbox[allRoundACounters[j][k]]);
                //         }
                //     }
                //     xCounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, xCounter) + 1;
                // }
                // for (const auto& clause : formula) {
                //     for (int32_t lit : clause) target << lit << " ";
                //     target << "0\n";
                //     clauseCounter++;
                // }
                // weights.clear();
                // literals.clear();
                // 第二组约束
                for (int i = 0; i < this->finalResults.size(); ++i) {
                    //todo 为什么j要这样循环啊
                    for (int j = 0; j < i + 1; ++j) {
                        for (int k = 0; k < this->allRoundACounters[j].size(); ++k) {
                            weights.push_back(1);
                            literals.push_back(AtoSbox[allRoundACounters[j][k]]);
                        }
                    }
                    xCounter = pb2cnf.encodeGeq(weights, literals, finalResults[i], formula, xCounter) + 1;
                }
                for (const auto &clause: formula) {
                    for (int32_t lit: clause) target << lit << " ";
                    target << "0\n";
                    clauseCounter++;
                }
                weights.clear();
                literals.clear();
                target.close();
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
                target << "p cnf " << xCounter - 1 << " " << clauseCounter + this->differentialCharacteristic.size()-1 << "\n";
                // for (int i = 0; i < this->blockSize; ++i) {
                //     if (i != this->blockSize - 1) {
                //         target << i + 1 << " ";
                //     }
                // }
                // target << this->blockSize << " 0\n";
                for (int j = 0; j < this->differentialCharacteristic.size() - 1; ++j) {
                    for (int k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                        if (k != this->differentialCharacteristic[j].size() - 1)
                            target << std::to_string(this->differentialCharacteristic[j][k]) << " ";
                        else
                            target  << std::to_string(this->differentialCharacteristic[j][k]);
                    }
                    target << " 0\n";
                }
                target << model;
                target.close();
            }
        }




        std::string satresult, ls, unsatresult, unls;
        std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                                 std::to_string(this->currentRound) + "_" + std::to_string(this->mode == "AS" ? this->activesbox : this->countProbability) +
                                 "-solution.out";
        std::string command = "/usr/local/bin/cadical -t 86400 " + this->modelPath + " > " + rasolution;


        //system(("/usr/local/bin/kissat --time=86400 " + this->modelPath + " > " + rasolution).c_str());

        //mallob
        system(("/usr/local/bin/mallob -mono=" + this->modelPath +" -t=16 -q " + "-s2f=" + rasolution).c_str());


        //system(("/usr/local/bin/glucose-syrup -nthreads=16 -model " + this->modelPath + " > " + rasolution).c_str());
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


        //etime = time(NULL);
        auto e_time = std::chrono::high_resolution_clock::now();
        auto dur = std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count();
        double tTime = (double) dur / 1000;
        //double ttTime = difftime( etime, stime);

        if (satresult.length() == 0 && unsatresult.length() > 0 || cardinality == 0) {

            this->roundSatTime.push_back(tTime);

            this->satTime.push_back(this->roundSatTime);
            this->roundSatTime.clear();

            flagsat = true;

            if (this->mode == "AS"  && unsatresult.length() == 0 && activesbox == 0) activesbox = -1;
            if (this->mode == "DC"  && unsatresult.length() == 0 && countProbability == 0) countProbability = -1;

        } else if (satresult.length() > 0 && unsatresult.length() == 0) {
            flagsat = false;

            int  target;
            target = countTrueVarsInSolution(rasolution,AtoSbox);

            this->roundSatTime.push_back(tTime);

            this->tanNameMxIndex.clear();
            this->rtnMxIndex.clear();
            this->rtnIdxSave.clear();

            this->AtoSbox.clear();
            this->clauseCounter = 0;
            this->auxiliary_var_u.clear();
            //向下搜索
            activesbox = min(target - 1,activesbox-1);
            //activesbox--;
            num++;
            this->dp_weight.clear();
            countProbability--;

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
    }

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;
    //end_time = time(NULL);
    //this->timeTime = difftime( end_time, star_time);
}

void DiffSBSAT::solver_maxsat() {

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

            if (this->mode == "AS") {
                for (int i = 0; i < AtoSbox.size(); i++) {
                    target << "1 -" << AtoSbox[i] << " 0\n";
                }

            }
            if (this->mode == "DC") {
                for (int i = 0; i < dp_weight.size() ; i++) {
                    target << "1 -" << dp_weight[i] << " 0\n";
                }
            }
            target.close();
        }
    }


    std::string satresult, ls, unsatresult, unls;
    std::string rasolution = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                             std::to_string(this->currentRound) + "-solution.out";
    std::string command = "/home/ouyang/WMaxCDCL2024/bin/starexec_run_wmaxcdcl-openwbo1200 " + this->modelPath + " > " + rasolution;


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
        activesbox = number;// 将整数赋值给 activesbox
        countProbability = number;

    }

    olineFile.close();

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count();
    this->timeTime = (double) duration / 1000;

}

std::string DiffSBSAT::formatWeight(long long value) const {
    if (value < 0) return "-1";
    if (value % this->weightScale == 0) return std::to_string(value / this->weightScale);
    std::ostringstream oss;
    oss << std::setprecision(12) << static_cast<double>(value) / this->weightScale;
    return oss.str();
}

void DiffSBSAT::solver_split(bool evaluationMode) {
    auto start_time = std::chrono::high_resolution_clock::now();

    struct CountGroup {
        int weight = 0;
        std::vector<int> literals;
        std::vector<size_t> positions;
    };

    auto clearState = [&]() {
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
    };

    std::vector<CountGroup> groups;
    std::vector<size_t> roundEnds;
    bool roundsAligned = false;

    auto buildBaseModel = [&](const std::string &path) {
        clearState();
        this->modelPath = path;
        system(("rm -f " + this->modelPath).c_str());
        cryptanalysis();

        std::map<int, CountGroup, std::greater<int>> grouped;
        grouped[this->weightScale].weight = this->weightScale;
        for (size_t i = 0; i < this->dp_weight.size(); ++i) {
            int w = this->dp_weight_value[i];
            auto &g = grouped[w];
            g.weight = w;
            g.literals.push_back(this->dp_weight[i]);
            g.positions.push_back(i);
        }
        groups.clear();
        for (auto &entry : grouped) groups.push_back(std::move(entry.second));

        roundEnds.clear();
        size_t acc = 0;
        for (const auto &r : this->allRoundPCounters) {
            acc += r.size();
            roundEnds.push_back(acc);
        }
        roundsAligned = static_cast<int>(roundEnds.size()) == this->currentRound &&
                        acc == this->dp_weight.size();
    };

    // 从求解器输出中解析赋值，同时兼容 mallob ([...]) 与标准 DIMACS (v ...)
    auto parseSolution = [&](const std::string &solPath, int numVars, std::vector<char> &assign) {
        assign.assign(static_cast<size_t>(numVars) + 1, 0);
        std::ifstream fin(solPath);
        std::string line;
        bool afterSat = false;
        while (std::getline(fin, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.rfind("s ", 0) == 0) {
                if (line.find("SATISFIABLE") != std::string::npos && line.find("UNSATISFIABLE") == std::string::npos)
                    afterSat = true;
                continue;
            }
            bool vLine = line.rfind("v ", 0) == 0;
            bool arrLine = afterSat && line.find('[') != std::string::npos;
            if (!vLine && !arrLine) continue;
            std::string body = vLine ? line.substr(1) : line;
            for (char &ch : body)
                if (ch == '[' || ch == ']' || ch == ',') ch = ' ';
            std::istringstream iss(body);
            long long lit;
            while (iss >> lit) {
                if (lit == 0) { if (vLine) break; continue; }
                long long v = std::llabs(lit);
                if (lit > 0 && v <= numVars) assign[static_cast<size_t>(v)] = 1;
            }
        }
    };

    std::vector<long long> proven;
    if (!evaluationMode && this->speedup2 && this->startRound == 1 &&
        static_cast<int>(this->finalResults.size()) == this->currentRound - 1)
        proven.assign(this->finalResults.begin(), this->finalResults.end());
    long long knownLower = (!evaluationMode && !this->finalResults.empty())
                           ? std::max<long long>(0, this->finalResults.back()) : 0;

    // 预构建一次以获取分组与分组长度
    std::string baseTmp = this->pathPrefix + "models/" + this->pathSuffix +
                          std::to_string(this->currentRound) + "_round_split_base.cnf";
    buildBaseModel(baseTmp);
    system(("rm -f " + baseTmp).c_str());
    if (!proven.empty() && !roundsAligned) proven.clear();

    long long evaluationBound = -1;
    if (evaluationMode) {
        if (this->evaluationSize == 0) this->evaluationSize = this->blockSize;
        long long num = static_cast<long long>(this->weightScale) * this->currentRound * this->evaluationSize;
        evaluationBound = (num + this->totalRoundNum - 1) / this->totalRoundNum - 1;
    }

    int querySeq = 0;
    auto runQuery = [&](const std::vector<int> &caps, std::vector<char> &assign,
                        std::string &outModel, std::string &outSol) -> int {
        // 返回: 1 = SAT, 0 = UNSAT, -1 = UNKNOWN
        auto s_time = std::chrono::high_resolution_clock::now();
        std::string tag = "split_" + std::to_string(++querySeq);
        outModel = this->pathPrefix + "models/" + this->pathSuffix +
                   std::to_string(this->currentRound) + "_round_model_" + tag + ".cnf";
        outSol = this->pathPrefix + "results/" + this->pathSuffix + "Round" +
                 std::to_string(this->currentRound) + "_" + tag + "-solution.out";
        buildBaseModel(outModel);

        std::vector<int> effCaps(groups.size());
        for (size_t g = 0; g < groups.size(); ++g)
            effCaps[g] = g < caps.size() ? caps[g] : static_cast<int>(groups[g].literals.size());

        std::vector<std::vector<std::vector<int>>> groupAux(groups.size());
        for (size_t g = 0; g < caps.size() && g < groups.size(); ++g) {
            std::vector<int> lits = groups[g].literals;
            int n = static_cast<int>(lits.size());
            int k = effCaps[g];
            if (k >= n) continue;
            if (k < 0) {
                std::ofstream scons(this->modelPath, std::ios::app);
                scons << "0\n";
                this->clauseCounter++;
                continue;
            }
            if (k == 0) {
                std::ofstream scons(this->modelPath, std::ios::app);
                for (int lit : lits) {
                    scons << "-" << lit << " 0\n";
                    this->clauseCounter++;
                }
                continue;
            }
            groupAux[g].assign(n - 1, std::vector<int>(k));
            for (int i = 0; i < n - 1; ++i)
                for (int j = 0; j < k; ++j)
                    groupAux[g][i][j] = this->xCounter++;
            DiffSATcons::SequentialEncoding(this->modelPath, lits, groupAux[g], n, k, this->clauseCounter);
        }

        // Matsui 边界条件投影到各组计数器
        if (!proven.empty()) {
            for (int r = 1; r < this->currentRound; ++r) {
                size_t cut = roundEnds[r - 1];
                long long prefixLower = proven[r - 1];
                long long suffixLower = proven[this->currentRound - r - 1];
                std::vector<int> split(groups.size());
                long long maxPrefix = 0, maxSuffix = 0;
                for (size_t h = 0; h < groups.size(); ++h) {
                    const auto &pos = groups[h].positions;
                    split[h] = static_cast<int>(std::lower_bound(pos.begin(), pos.end(), cut) - pos.begin());
                    int sz = static_cast<int>(pos.size());
                    maxPrefix += static_cast<long long>(groups[h].weight) * std::min(effCaps[h], split[h]);
                    maxSuffix += static_cast<long long>(groups[h].weight) * std::min(effCaps[h], sz - split[h]);
                }
                for (size_t g = 0; g < groups.size(); ++g) {
                    if (groupAux[g].empty()) continue;
                    std::vector<int> lits = groups[g].literals;
                    int n = static_cast<int>(lits.size());
                    int k = effCaps[g];
                    long long w = groups[g].weight;
                    long long ownPrefix = w * std::min(k, split[g]);
                    long long ownSuffix = w * std::min(k, n - split[g]);

                    long long missing = prefixLower - (maxPrefix - ownPrefix);
                    if (missing > 0) {
                        long long m = k - (missing + w - 1) / w;
                        if (m < k) {
                            DiffSATcons::BoundingConditionCase3(
                                this->modelPath, lits, groupAux[g], split[g],
                                static_cast<int>(std::max<long long>(m, -1)), k, this->clauseCounter);
                        }
                    }
                    missing = suffixLower - (maxSuffix - ownSuffix);
                    if (missing > 0) {
                        long long m = k - (missing + w - 1) / w;
                        if (m < k) {
                            DiffSATcons::BoundingConditionCase1(
                                this->modelPath, lits, groupAux[g], split[g],
                                static_cast<int>(std::max<long long>(m, -1)), this->clauseCounter);
                        }
                    }
                }
            }
        }

        // 写入 DIMACS 头及非零差分约束（与 solver_para / solver_BS 一致）
        std::ifstream file(this->modelPath);
        std::string model, line;
        while (getline(file, line)) { model += line + "\n"; }
        file.close();
        if (!model.empty()) {
            std::ofstream target(this->modelPath, std::ios::trunc);
            size_t extra = this->differentialCharacteristic.empty() ? 0 : this->differentialCharacteristic.size() - 1;
            target << "p cnf " << xCounter - 1 << " " << clauseCounter + extra << "\n";
            for (size_t j = 0; j < extra; ++j) {
                for (size_t k = 0; k < this->differentialCharacteristic[j].size(); ++k) {
                    target << this->differentialCharacteristic[j][k];
                    if (k + 1 != this->differentialCharacteristic[j].size()) target << " ";
                }
                target << " 0\n";
            }
            target << model;
            target.close();
        }

        system(("/usr/local/bin/mallob -mono=" + this->modelPath + " -t=" +
                std::to_string(this->gurobiThreads) + " > " + outSol).c_str());

        std::string solutionout = this->pathPrefix + "results/" + this->pathSuffix + "SatSolution.out";
        std::string unsolutionout = this->pathPrefix + "results/" + this->pathSuffix + "UnsatSolution.out";
        system(("> " + solutionout).c_str());
        system(("> " + unsolutionout).c_str());
        system(("sed -n '/s SATISFIABLE/p' " + outSol + " > " + solutionout).c_str());
        system(("sed -n '/s UNSATISFIABLE/p' " + outSol + " > " + unsolutionout).c_str());

        std::string satresult, unsatresult, ls;
        std::ifstream satsol(solutionout), unsatsol(unsolutionout);
        while (getline(satsol, ls)) satresult += ls + "\n";
        while (getline(unsatsol, ls)) unsatresult += ls + "\n";
        satsol.close();
        unsatsol.close();

        auto e_time = std::chrono::high_resolution_clock::now();
        double tTime = (double) std::chrono::duration_cast<std::chrono::milliseconds>(e_time - s_time).count() / 1000.0;

        if (!satresult.empty() && unsatresult.empty()) {
            this->roundSatTime.push_back(tTime);
            parseSolution(outSol, this->xCounter - 1, assign);
            return 1;
        }
        if (satresult.empty() && !unsatresult.empty()) {
            this->roundUnsatTime.push_back(tTime);
            return 0;
        }
        return -1;
    };

    auto calcWeight = [&](const std::vector<char> &assign) {
        long long total = 0;
        for (size_t i = 0; i < this->dp_weight.size(); ++i)
            if (assign.at(static_cast<size_t>(this->dp_weight[i])))
                total += this->dp_weight_value[i];
        return total;
    };
    auto calcIntCount = [&](const std::vector<char> &assign) {
        int cnt = 0;
        for (int lit : groups.front().literals)
            cnt += assign.at(static_cast<size_t>(lit));
        return cnt;
    };

    long long best = -1;
    std::vector<char> bestAssign;
    bool evalSat = false, evalUnsat = false, aborted = false;

    auto updateBest = [&](const std::vector<char> &assign) -> bool {
        long long w = calcWeight(assign);
        if (evaluationMode) {
            if (w <= evaluationBound) {
                best = w;
                bestAssign = assign;
                evalSat = true;
                return true;
            }
            return false;
        }
        if (best < 0 || w < best) {
            best = w;
            bestAssign = assign;
        }
        return false;
    };

    long long fracMax = 0;
    for (size_t g = 1; g < groups.size(); ++g)
        fracMax += static_cast<long long>(groups[g].weight) * groups[g].literals.size();

    int low = 0;
    int high = static_cast<int>(groups.front().literals.size());
    if (knownLower > fracMax)
        low = static_cast<int>(std::min<long long>(high, (knownLower - fracMax + this->weightScale - 1) / this->weightScale));
    if (evaluationMode)
        high = static_cast<int>(std::min<long long>(high, evaluationBound < 0 ? -1 : evaluationBound / this->weightScale));

    // 第一阶段：求整数位总数的最小值（与 solverch 风格一致：sat 递增，其余二分）
    bool phase1Done = false;
    std::vector<char> assign;
    std::string mPath, sPath;

    if (evaluationMode && high < low) {
        evalUnsat = true;
        phase1Done = true;
    } else if (this->solverch == "sat") {
        // 递增搜索最小整数位数
        while (low <= high) {
            int st = runQuery({low}, assign, mPath, sPath);
            if (st == 1) {
                if (updateBest(assign)) { phase1Done = true; break; }
                low = std::min(low, calcIntCount(assign));
                break;
            } else if (st == 0) {
                low++;
            } else {
                aborted = true;
                phase1Done = true;
                break;
            }
        }
        if (!phase1Done && low > high) {
            evalUnsat = true;
            phase1Done = true;
        }
    } else {
        // 二分搜索最小整数位数
        int st = runQuery({high}, assign, mPath, sPath);
        if (st == 1) {
            if (updateBest(assign)) {
                phase1Done = true;
            } else {
                high = std::min(high, calcIntCount(assign));
                while (low < high) {
                    int mid = low + (high - low) / 2;
                    int mst = runQuery({mid}, assign, mPath, sPath);
                    if (mst == 1) {
                        if (updateBest(assign)) { phase1Done = true; break; }
                        high = calcIntCount(assign);
                    } else if (mst == 0) {
                        low = mid + 1;
                    } else {
                        aborted = true;
                        phase1Done = true;
                        break;
                    }
                }
            }
        } else if (st == 0) {
            evalUnsat = true;
            phase1Done = true;
        } else {
            aborted = true;
            phase1Done = true;
        }
    }

    // 第二阶段：按总权重从小到大枚举 (整数位计数, 各小数类计数) 组合
    if (!phase1Done && !aborted) {
        struct Profile {
            long long cost;
            std::vector<int> counts;
            size_t last;
        };
        auto cmp = [](const Profile &a, const Profile &b) {
            if (a.cost != b.cost) return a.cost > b.cost;
            return a.counts > b.counts;
        };
        std::priority_queue<Profile, std::vector<Profile>, decltype(cmp)> pq(cmp);
        long long limit = evaluationMode ? evaluationBound : best - 1;
        long long baseCost = static_cast<long long>(low) * this->weightScale;
        if (baseCost <= limit) {
            std::vector<int> initCounts(groups.size(), 0);
            initCounts.front() = low;
            pq.push({baseCost, std::move(initCounts), 0});
        }
        bool found = false;
        while (!pq.empty()) {
            Profile cur = pq.top();
            pq.pop();
            if (cur.cost >= knownLower) {
                int st = runQuery(cur.counts, assign, mPath, sPath);
                if (st == -1) { aborted = true; found = true; break; }
                if (st == 1) {
                    long long w = calcWeight(assign);
                    if (evaluationMode || best < 0 || w < best) {
                        best = w;
                        bestAssign = assign;
                    }
                    if (evaluationMode) evalSat = true;
                    found = true;
                    break;
                }
            }
            for (size_t i = cur.last; i < groups.size(); ++i) {
                if (groups[i].weight > limit - cur.cost ||
                    static_cast<size_t>(cur.counts[i]) >= groups[i].literals.size())
                    continue;
                Profile nxt = cur;
                nxt.counts[i]++;
                nxt.cost += groups[i].weight;
                nxt.last = i;
                pq.push(std::move(nxt));
            }
        }
        if (!found && evaluationMode) evalUnsat = true;
    }

    // 输出差分特征
    if (!bestAssign.empty()) {
        std::ofstream dc(this->diffCharacteristicPath, std::ios::trunc);
        for (size_t j = 0; j < this->differentialCharacteristic.size(); ++j) {
            dc << "state " << j << " : ";
            for (int v : this->differentialCharacteristic[j])
                dc << (bestAssign.at(static_cast<size_t>(v)) ? '1' : '0');
            dc << "\n";
        }
        dc << "total weight : " << formatWeight(best)
           << " (scaled " << best << " / " << this->weightScale << ")\n";
        dc.close();
    }

    this->satTime.push_back(this->roundSatTime);
    this->roundSatTime.clear();
    this->unsatTime.push_back(this->roundUnsatTime);
    this->roundUnsatTime.clear();

    auto end_time = std::chrono::high_resolution_clock::now();
    this->timeTime = (double) std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count() / 1000.0;

    if (evaluationMode) {
        if (evalUnsat) {
            this->securityFlag = true;
            this->securityRoundNumBound = this->currentRound;
            std::cout << "\n****************************************************************" << std::endl;
            std::cout << "the block cipher is security enough when the round number is : "
                      << this->currentRound << std::endl;
            std::cout << "****************************************************************\n" << std::endl;
        }
    } else {
        this->countProbability = aborted ? -1 : static_cast<int>(best);
    }
}

void DiffSBSAT::programGenModel() {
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
                    this->rndParamR = stoi(ele->getLhs()->getNodeName());
                    continue;
                }
                if (newRoundFlag and roundCounter > 0) {
                    if (ele->getNodeName() == "plaintext_push")
                        tempSizeCounter++;
                    if (ele->getOp() == ASTNode::CALL) {
                        this->blockSize = tempSizeCounter;
                        tempSizeCounter = 0;
                        roundFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
                        for (const auto& tproc : this->procedureHs) {
                            if (tproc->getName() == roundFuncId) {
                                roundFunctionGenModel(tproc);
                                if (this->mode == "AS") {
                                    int startACounter = this->lastRoundACounter;
                                    int endACounter = this->ACounter;
                                    this->lastRoundACounter = this->ACounter;
                                    std::vector<int> roundACounter;
                                    for (int i = startACounter; i < endACounter; ++i) {
                                        roundACounter.push_back(i);
                                    }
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
                if (roundFlag and modelCheckFlag) {
                    std::ifstream file;
                    file.open(this->modelPath);
                    std::string model, line;
                    while (getline(file, line)) {model += line + "\n";}
                    file.close();
                    if (model == "Subject To\n") {
                        // initial for next round;
                        this->tanNameMxIndex.clear();
                        this->rtnMxIndex.clear();
                        this->rtnIdxSave.clear();

                        this->AtoSbox.clear();
                        this->clauseCounter = 0;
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


void DiffSBSAT::roundFunctionGenModel(const ProcedureHPtr &procedureH) {
    this->constantTan.clear();
    this->consTanNameMxVal.clear();

    this->consTanNameMxVal[procedureH->getParameters().at(0).at(0)->getNodeName()] = this->rndParamR;
    this->constantTan.push_back(procedureH->getParameters().at(0).at(0)->getNodeName());

    std::string keyId = procedureH->getParameters().at(1).at(0)->getNodeName().substr(0, procedureH->getParameters().at(1).at(0)->getNodeName().find("0"));

    if (!this->rtnIdxSave.empty()) {
        for (int i = 0; i < this->rtnIdxSave.size(); ++i)
            this->tanNameMxIndex[procedureH->getParameters().at(2).at(i)->getNodeName()] = this->rtnIdxSave[i];
        this->rtnIdxSave.clear();
        this->rtnMxIndex.clear();
    } else {
        for (const auto & i : procedureH->getParameters().at(2)) {
            this->tanNameMxIndex[i->getNodeName()] = this->xCounter;
            this->xCounter++;
        }
        std::vector<int> inputC;
        for (int i = 1; i < this->xCounter; ++i) {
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
            ADDandMINUSGenModel(input1, input2, output, 1, false);
        }
        else if (ele->getOp() == ASTNode::MINUS) {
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
                input.push_back(ele->getLhs());
                i++;
                ele = procedureH->getBlock().at(i);
            }
            std::string sboxFuncId = ele->getLhs()->getNodeName().substr(0, ele->getLhs()->getNodeName().find("@"));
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
        }
        else if (ele->getOp() == ASTNode::SYMBOLINDEX) {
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
                    if (outputNum == 0) i--;
                    left = procedureH->getBlock().at(i)->getLhs();
                    MatrixVectorGenModel(left->getLhs(), left->getRhs(), output);
                } else
                    assert(false);
            }
        } else if (ele->getOp() == ASTNode::TOUINT) {
            if (ele->getLhs()->getOp() == ASTNode::BOXINDEX) {
                ThreeAddressNodePtr left = ele->getLhs();
                std::vector<int> leftIdx = extIdxFromTOUINTorBOXINDEX(left);
                int size = transNodeTypeSize(ele->getNodeType());
                for (int j = 0; j < size; ++j) {
                    this->tanNameMxIndex[ele->getNodeName() + "_$B$_" + std::to_string(j)] = leftIdx[j];
                }
            }
        }
        else if (ele->getOp() == ASTNode::MOD) {
            int leftVal, rightVal;
            if (this->consTanNameMxVal.count(ele->getLhs()->getNodeName()) != 0)
                leftVal = this->consTanNameMxVal[ele->getLhs()->getNodeName()];
            else if (ele->getLhs()->getOp() == ASTNode::NULLOP)
                leftVal = stoi(ele->getLhs()->getNodeName());
            else
                assert(false);

            if (this->consTanNameMxVal.count(ele->getRhs()->getNodeName()) != 0)
                rightVal = this->consTanNameMxVal[ele->getRhs()->getNodeName()];
            else if (ele->getRhs()->getOp() == ASTNode::NULLOP)
                rightVal = stoi(ele->getRhs()->getNodeName());
            else
                assert(false);

            this->consTanNameMxVal[ele->getNodeName()] = leftVal % rightVal;
            this->constantTan.push_back(ele->getNodeName());
        } else if (ele->getOp() == ASTNode::NOT) {
            if (this->tanNameMxIndex.count(ele->getLhs()->getNodeName()) != 0)
                this->tanNameMxIndex[ele->getNodeName()] = this->tanNameMxIndex[ele->getLhs()->getNodeName()];
            else
                assert(false);
        } else
            assert(false);

        if (!functionCallFlag) {
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX) {
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                for (const auto &pair: this->tanNameMxIndex) {
                    if (finderName == pair.first)
                        this->tanNameMxIndex[ele->getNodeName()] = pair.second;
                }
            }
            else {
                for (const auto &pair: this->tanNameMxIndex) {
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
    }

    for (const auto& rtn : procedureH->getReturns()) {
        for (const auto &pair: this->tanNameMxIndex) {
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
}



void DiffSBSAT::sboxFunctionGenModel(const ProcedureHPtr &procedureH, std::vector<ThreeAddressNodePtr> input, std::vector<ThreeAddressNodePtr> output) {
    this->sboxNameMxIndex.clear();
    std::vector<int> inputIdx;

    int idx = 0;
    for (const auto & i : procedureH->getParameters().at(0)) {
        this->sboxNameMxIndex[i->getNodeName()] = this->tanNameMxIndex[input[idx]->getNodeName()];
        inputIdx.push_back(this->tanNameMxIndex[input[idx]->getNodeName()]);
        idx++;
    }


    std::ofstream scons(this->modelPath, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        this->AtoSbox.push_back(this->xCounter);
        this->xCounter++;
        for (int i = 0;i < inputIdx.size();i++) {
            scons << "-" << inputIdx[i] << " " << AtoSbox[ACounter-1] << " 0\n";
            clauseCounter++;
        }
        scons << -AtoSbox[ACounter-1] ;
        for (int i = 0;i < inputIdx.size();i++) {
            scons << " " << inputIdx[i];
        }
        scons << " 0\n";
        clauseCounter++;
        ACounter++;

        scons.close();
    }

    bool functionCallFlag;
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

                    if (ele != nullptr and ele->getOp() == ASTNode::ADD and ele->getNodeName().substr(0, outputName.size()) == outputName)
                        continue;
                    else {
                        i--;
                        break;
                    }
                }
                ADDandMINUSGenModel(input1, input2, output, 2, true);
            }
        } else
            assert(false);

        if (!functionCallFlag) {
            if (ele->getLhs()->getNodeType() == NodeType::ARRAY and ele->getOp() == ASTNode::SYMBOLINDEX) {
                std::string finderName = ele->getLhs()->getNodeName() + "_$B$_" + ele->getRhs()->getNodeName();
                for (const auto &pair: this->sboxNameMxIndex) {
                    if (finderName == pair.first)
                        this->sboxNameMxIndex[ele->getNodeName()] = pair.second;
                }
            } else {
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

    this->sboxRtnIdxSave.clear();
    for (const auto& rtn : procedureH->getReturns()) {
        for (const auto &pair: this->sboxNameMxIndex) {
            if (rtn->getNodeName() == pair.first) {
                this->sboxRtnIdxSave.push_back(pair.second);
            }
        }
    }

    for (int i = 0; i < output.size(); ++i) {
        this->tanNameMxIndex[output[i]->getNodeName()] = this->sboxRtnIdxSave[i];
    }
}



void DiffSBSAT::XORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
                             const ThreeAddressNodePtr &result, bool ifSboxFuncCall) {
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

    if (ifSboxFuncCall) {
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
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
    if (ifSboxFuncCall) {
        this->sboxNameMxIndex[result->getNodeName()] = outputIdx;
    } else {
        this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    }
    this->xCounter++;
    DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx,clauseCounter);
    /*switch (this->xorConSel) {
        case 1:
            DiffMILPcons::bXorC1(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
            break;
        case 2:
            DiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
        case 3:
            DiffMILPcons::bXorC3(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dCounter);
            break;
        default:
            DiffMILPcons::bXorC2(this->modelPath, inputIdx1, inputIdx2, outputIdx);
            break;
    }*/
}


void DiffSBSAT::ANDandORGenModel(const ThreeAddressNodePtr &left, const ThreeAddressNodePtr &right,
                                  const ThreeAddressNodePtr &result, bool ifSboxFuncCall) {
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

    if (ifSboxFuncCall) {
        if (left->getOp() == ASTNode::SYMBOLINDEX and left->getLhs()->getNodeType() != NodeType::UINT1) {
            for (const auto& pair : this->sboxNameMxIndex) {
                if (pair.first == left->getLhs()->getNodeName() + "_$B$_" + left->getRhs()->getNodeName()) {
                    inputIdx1 = pair.second;
                    this->sboxNameMxIndex[left->getNodeName()] = inputIdx1;
                }
            }
        } else if (left->getOp() == ASTNode::NOT) {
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

    if (ifSboxFuncCall) {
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
    this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    this->xCounter++;
    if (mode == "AS")
        DiffSATcons::bAndOr(this->modelPath, inputIdx1, inputIdx2, outputIdx,clauseCounter);
    else if (mode == "DC") {
        dp_weight.push_back(xCounter);
        dp_weight_value.push_back(this->weightScale);
        DiffSATcons::bAndOr_dp(this->modelPath, inputIdx1, inputIdx2, outputIdx, xCounter,clauseCounter);
        xCounter++;
        PCounter++;
    }

    else
        assert(false);
}


void DiffSBSAT::SboxGenModel(const ThreeAddressNodePtr &sbox, const ThreeAddressNodePtr &input,
                              const ThreeAddressNodePtr &output) {
    std::vector<int> inputIdx = extIdxFromTOUINTorBOXINDEX(input);
    int outputSize = sboxOutputSize[sbox->getNodeName()];
    std::vector<int> outputIdx;
    for (int i = 0; i < outputSize; ++i) {
        outputIdx.push_back(this->xCounter);
        this->tanNameMxIndex[output->getNodeName() + "_$B$_" + std::to_string(i)] = this->xCounter;
        this->xCounter++;
    }






    if (this->mode == "AS") {
        this->AtoSbox.push_back(this->xCounter);
        this->xCounter++;
        DiffSATcons::bSbox(this->modelPath, inputIdx, outputIdx, this->sboxCnf[sbox->getNodeName()],this->ACounter,
            this->AtoSbox,sboxIfInjective[sbox->getNodeName()],clauseCounter);

        /*switch (this->sboxConSel) {
            case 1:
                DiffMILPcons::bSboxC1(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->branchNumMin[sbox->getNodeName()], this->dCounter, this->ACounter, sboxIfInjective[sbox->getNodeName()]);
                break;
            case 2:
                DiffMILPcons::bSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter, sboxIfInjective[sbox->getNodeName()]);
                break;
            case 3:
                DiffMILPcons::bSboxC3(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter);
                break;
            default:
                DiffMILPcons::bSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->ACounter, sboxIfInjective[sbox->getNodeName()]);
        }*/
    } else if (this->mode == "DC") {
        std::vector<int> weight_idx;
        const std::string sboxName = sbox->getNodeName();
        const int weightNum = this->sboxWeightNum.count(sboxName) ? this->sboxWeightNum[sboxName] : this->sbox_weight_num;
        for (int i = 0; i < weightNum; i++) {
            this->dp_weight.push_back(xCounter);
            this->dp_weight_value.push_back(this->sboxBitWeights[sboxName][i]);
            weight_idx.push_back(xCounter);
            xCounter++;
        }
        this->PCounter += weightNum;
        DiffSATcons::bSbox_dp(this->modelPath, inputIdx, outputIdx, this->sboxCnf[sboxName], weight_idx,
            weightNum, sboxIfInjective[sboxName], clauseCounter);

        weight_idx.clear();

        /*switch (this->sboxConSel) {
            case 1:
                DiffMILPcons::dSboxC1(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->branchNumMin[sbox->getNodeName()], this->dCounter, this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
                break;
            case 2:
                DiffMILPcons::dSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
                break;
            case 3:
                DiffMILPcons::dSboxC3(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, this->sboxExtWeighted.size());
                break;
            default:
                DiffMILPcons::dSboxC2(this->modelPath, inputIdx, outputIdx, this->sboxIneqs[sbox->getNodeName()],
                                      this->PCounter, sboxIfInjective[sbox->getNodeName()], this->sboxExtWeighted.size());
        }*/
    } else
        assert(false);
}

void DiffSBSAT::PboxGenModel(const ThreeAddressNodePtr &pbox, const ThreeAddressNodePtr &input,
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


void DiffSBSAT::MatrixVectorGenModel(const ThreeAddressNodePtr &pboxm, const ThreeAddressNodePtr &input,
                                      const vector<ThreeAddressNodePtr> &output) {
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

    std::vector<std::vector<int>> Matrix;
    std::vector<int> pboxmValue = pboxM[pboxm->getNodeName()];
    int rowSize = inputTAN.size(), rowCounter = 0;
    std::vector<int> tempRow;
    for (int & i : pboxmValue) {
        tempRow.push_back(i);
        rowCounter++;
        if (rowCounter == rowSize) {
            Matrix.push_back(tempRow);
            tempRow.clear();
            rowCounter = 0;
        }
    }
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

    int eleSize;
    if (inputTAN[0]->getNodeType() == NodeType::PARAMETER)
        eleSize = 1;
    else
        eleSize = transNodeTypeSize(inputTAN[0]->getNodeType());

    if (eleSize != 1) {
        std::vector<std::vector<std::string>> MatrixStr;
        for (const auto& row : Matrix) {
            std::vector<std::string> tt;
            for (auto ele: row) {
                std::string eleB = std::to_string(utilities::d_to_b(ele));
                for (int i = eleB.size(); i < eleSize; ++i)
                    eleB = "0" + eleB;
                tt.push_back(eleB);
            }
            MatrixStr.push_back(tt);
        }
        int module = Ffm[2][int(pow(2, (eleSize - 1)))];
        std::string moduleStr = std::to_string(utilities::d_to_b(module));
        for (int i = moduleStr.size(); i < eleSize; ++i)
            moduleStr = "0" + moduleStr;
        std::vector<int> moduleVec;
        for (char i : moduleStr) {
            if (i == '0') moduleVec.push_back(0);
            else if (i == '1') moduleVec.push_back(1);
        }

        std::map<ThreeAddressNodePtr, std::vector<ThreeAddressNodePtr>> MoutMap;
        std::map<ThreeAddressNodePtr, std::vector<std::string>> MoutMapMatrix;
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

        std::map<ThreeAddressNodePtr, std::vector<int>> MoutIdxMap;
        std::map<ThreeAddressNodePtr, std::vector<int>> MintIdxMap;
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

        std::map<std::vector<int>, std::vector<std::vector<int>>> MoutIdxIntIdxes;
        std::map<std::vector<int>, std::vector<int>> MoutIdxOverflowIdxes;

        auto item = MoutMap.begin();
        auto itemMoutMatrix = MoutMapMatrix.begin();
        for (int i = 0; i < MoutMap.size(); ++i) {
            std::vector<std::vector<int>> tMapIdxes;
            std::vector<int> tOverflows;
            for (int j = 0; j < itemMoutMatrix->second.size(); ++j) {
                std::vector<int> x_i = MintIdxMap[item->second[j]];
                std::string M_ij = itemMoutMatrix->second[j];
                int shiftNum = 0;

                for (int k = 0; k < eleSize; ++k) {
                    if (M_ij[eleSize - 1 - k] == '1') {
                        if (k > 0) {
                            for (int l = 0; l < k; ++l) {
                                auto finder = std::find(tOverflows.begin(), tOverflows.end(), x_i[l]);
                                if (finder != tOverflows.end())
                                    tOverflows.erase(finder);
                                else
                                    tOverflows.push_back(x_i[l]);
                            }
                            tMapIdxes.push_back(shiftVec(x_i, k));
                        } else {
                            tMapIdxes.push_back(x_i);
                        }
                    } else if (M_ij[eleSize - 1 - k] == '0')
                        continue;
                    shiftNum++;
                }
            }
            MoutIdxIntIdxes[MoutIdxMap[item->first]] = tMapIdxes;
            MoutIdxOverflowIdxes[MoutIdxMap[item->first]] = tOverflows;
            item++;
            itemMoutMatrix++;
        }




        vector<vector<int>> inputIdx;
        auto itemMint = MintIdxMap.begin();
        for (int i = 0; i < MintIdxMap.size(); ++i) {
            inputIdx.push_back(itemMint->second);
            itemMint++;
        }

        /*//转换成等价矩阵
        if (inputIdx[0].size() == 4)
            this->eq_pboxm = convertMatrix_4(Matrix);
        else if (inputIdx[0].size() == 8)A
            this->eq_pboxm = convertMatrix_8(Matrix);*/

        //转换成等价矩阵
        this->eq_pboxm = PRMatrixGen(Matrix,Ffm,inputIdx[0].size());
        std::vector<vector<int>> eq_pboxm_test = eq_pboxm;
        // for (size_t i = 0; i < eq_pboxm.size(); ++i) {
        //     for (size_t j = 0; j < eq_pboxm[i].size(); ++j) {
        //         std::cout << eq_pboxm[i][j]  <<(j + 1 == eq_pboxm[i].size() ? "// \n" : " & ");
        //     }
        // }

        auto itemMOidx = MoutIdxMap.begin();

        for (int i = 0; i < MoutIdxMap.size(); ++i) {

            int rowcount = i * itemMOidx->second.size();

            DiffSATcons::bMatrixEntry(this->modelPath, inputIdx, itemMOidx->second,this->eq_pboxm,
                rowcount,xCounter,clauseCounter);

            itemMOidx++;
        }
    } else {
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
                    multiXORGenModel12(pair.second, pair.first);

            }
            else {
                int rrr = this->tanNameMxIndex[pair.second.at(0)->getNodeName()];
                this->tanNameMxIndex[pair.first->getNodeName()] = this->tanNameMxIndex[pair.second.at(0)->getNodeName()];
            }
        }
    }
}


void DiffSBSAT::multiXORGenModel12(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result) {
    ThreeAddressNodePtr input1 = input[0], input2 = input[1];
    int inputIdx1 = 0, inputIdx2 = 0;
    for (const auto& pair : this->tanNameMxIndex) {
        if (pair.first == input1->getNodeName())
            inputIdx1 = pair.second;
        if (pair.first == input2->getNodeName())
            inputIdx2 = pair.second;
    }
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
    switch (matrixConSel) {
        case 1:
            DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
            break;
        case 2:
            DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
            break;
        default:
            DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
    }

    if (input.size() > 2) {
        for (int i = 2; i < input.size(); ++i) {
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
                    DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
                    break;
                case 2:
                    DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
                    break;
                default:
                    DiffSATcons::bXor(this->modelPath, inputIdx1, inputIdx2, outputIdx, clauseCounter);
            }
        }
    }
}


void DiffSBSAT::multiXORGenModel3(std::vector<ThreeAddressNodePtr> input, ThreeAddressNodePtr result) {
    std::vector<int> inputIdx;
    for (auto ele : input) {
        bool finder = false;
        for (const auto& pair : this->tanNameMxIndex) {
            if (pair.first == ele->getNodeName()) {
                inputIdx.push_back(pair.second);
                finder = true;
            }
        }
        if (!finder) {
            inputIdx.push_back(0);
        }
    }

    for (int i = 0; i < inputIdx.size(); ++i) {
        if (inputIdx[i] == 0) {
            if (!this->rtnIdxSave.empty()) {
                inputIdx[i] = this->rtnIdxSave.front();
                this->rtnIdxSave.erase(this->rtnIdxSave.cbegin());
                this->tanNameMxIndex[input[i]->getNodeName()] = inputIdx[i];
            } else {
                inputIdx[i] = this->xCounter;
                this->tanNameMxIndex[input[i]->getNodeName()] = inputIdx[i];
                this->xCounter++;
            }
        }
    }

    int outputIdx = this->xCounter;
    this->xCounter++;
    this->tanNameMxIndex[result->getNodeName()] = outputIdx;
    DiffMILPcons::bNXorC3(this->modelPath, inputIdx, outputIdx, this->yCounter);
}


void DiffSBSAT::ADDandMINUSGenModel(vector<ThreeAddressNodePtr> &input1, vector<ThreeAddressNodePtr> &input2,
                                     const vector<ThreeAddressNodePtr> &output, int AddOrMinus, bool ifSboxFuncCall) {
    std::vector<int> inputIdx1, inputIdx2;
    std::vector<std::vector<ThreeAddressNodePtr>> input = {input1, input2};
    if (ifSboxFuncCall) {
        for (auto in: input1) {
            if (this->sboxNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx1.push_back(this->sboxNameMxIndex.find(in->getNodeName())->second);
            } else if (!this->sboxRtnIdxSave.empty()) {
                this->sboxNameMxIndex[in->getNodeName()] = this->sboxRtnIdxSave.front();
                inputIdx1.push_back(this->sboxRtnIdxSave.front());
                this->sboxRtnIdxSave.erase(this->sboxRtnIdxSave.cbegin());
            } else {
                this->sboxNameMxIndex[in->getNodeName()] = this->xCounter;
                inputIdx1.push_back(this->xCounter);
                this->xCounter++;
            }
        }
    } else {
        for (auto in: input1) {
            if (this->tanNameMxIndex.count(in->getNodeName()) != 0) {
                inputIdx1.push_back(this->tanNameMxIndex.find(in->getNodeName())->second);
            } else if (!this->rtnIdxSave.empty()) {
                this->tanNameMxIndex[in->getNodeName()] = this->rtnIdxSave.front();
                inputIdx1.push_back(this->rtnIdxSave.front());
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
            DiffSATcons::bAdd(this->modelPath, inputIdx1, inputIdx2, outputIdx, xCounter, clauseCounter);
        /*else if (AddOrMinus == 2)
            DiffMILPcons::bAddC(this->modelPath, outputIdx, inputIdx2, inputIdx1, this->ARXineqs, dCounter, PCounter);
        */
        else
            assert(false);
    } else if (this->mode == "DC") {
        if (AddOrMinus == 1) {
            DiffSATcons::bAdd_dp(this->modelPath, inputIdx1, inputIdx2, outputIdx, this->dp_weight, xCounter, clauseCounter,PCounter);
            while (this->dp_weight_value.size() < this->dp_weight.size())
                this->dp_weight_value.push_back(this->weightScale);
        }
        /*else if (AddOrMinus == 2)
            DiffMILPcons::dAddC(this->modelPath, outputIdx, inputIdx2, inputIdx1, this->ARXineqs, dCounter, PCounter);
        */
        else
            assert(false);
    } else
        assert(false);
}

