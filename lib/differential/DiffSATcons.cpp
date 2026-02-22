//
// Created by ROG on 2024/9/25.
//

#include "differential/DiffSATcons.h"
#include <differential/DiffSWSAT.h>
#include <algorithm>

void DiffSATcons::wXor(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wXOR ! " << std::endl;
    } else {
        scons << inputIdx1 << " " << inputIdx2 << " " << -(outputIdx) << " 0\n";
        scons << inputIdx1 << " " << -(inputIdx2) << " " << outputIdx << " 0\n";
        scons << -(inputIdx1) << " " << inputIdx2 << " " << outputIdx << " 0\n";
        //scons << -(inputIdx1) << " " << -(inputIdx2) << " " << -(outputIdx) << " 0\n";
        clauseCounter += 3;
    }
    scons.close();
}

void DiffSATcons::wAndOr(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bAndC1 ! " << std::endl;
    } else {
        scons << inputIdx1 << " " << inputIdx2 << " -" << outputIdx << " 0\n";
        clauseCounter++;
    }
    scons.close();
}

void DiffSATcons::n_wxor(std::string path, std::vector<int> inputIdx, int outputIdx, int &ACounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wXOR ! " << std::endl;
    } else {
        int inputIdx1 = inputIdx[0];
        int inputIdx2 = inputIdx[1];
        int outputIdx_ = ACounter;

        wXor(path,inputIdx1,inputIdx2,outputIdx_,clauseCounter);

        ACounter++;

        for (int i = 2;i < inputIdx.size() - 1;i++) {
            inputIdx1 = outputIdx_;
            inputIdx2 = inputIdx[i];
            outputIdx_ = ACounter;
            wXor(path,inputIdx1,inputIdx2,outputIdx_,clauseCounter);
            ACounter++;
        }

        inputIdx1 = outputIdx_;
        inputIdx2 = inputIdx[inputIdx.size() - 1];
        wXor(path,inputIdx1,inputIdx2,outputIdx,clauseCounter);
    }
    scons.close();
}

void DiffSATcons::branch(std::string path, int inputIdx, int outputIdx1, int outputIdx2, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of branch ! " << std::endl;
    } else {
        scons << inputIdx << " " << outputIdx1 << " 0\n";
        scons << inputIdx << " " << -outputIdx1 << " 0\n";
        scons << inputIdx << " " << outputIdx2 << " 0\n";
        scons << inputIdx << " " << -outputIdx2 << " 0\n";
        clauseCounter += 4;
    }
    scons.close();
}

void DiffSATcons::wLinear(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,int branchMin, int branchMax, int &ACounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of branch ! " << std::endl;
    } else {

        int n = inputIdx.size();
        std::vector<std::vector<int>> clauses = generateCombinations(2 * n,1,branchMin - 1);
        for (auto clause : clauses) {
            for (int i = 0;i < clause.size();i++) {
                if (i < inputIdx.size()) {
                    if (clause[i] == 0) {
                        scons << inputIdx[i] << " ";
                    } else if (clause[i] == 1) {
                        scons << "-" << inputIdx[i] << " ";
                    }
                } else if (i < inputIdx.size() + outputIdx.size()){
                    if (clause[i] == 0) {
                        scons << outputIdx[i - inputIdx.size()] << " ";
                    } else if (clause[i] == 1) {
                        scons << "-" << outputIdx[i - inputIdx.size()] << " ";
                    }
                }
            }
            scons << "0\n";
            clauseCounter++;
        }


        if (n > branchMin) {
            std::vector<std::vector<int>> clauses_back = generateCombinations_back(2 * n,branchMin,n);
            for (auto clause : clauses_back) {
                for (int i = 0;i < clause.size();i++) {
                    if (i < inputIdx.size()) {
                        if (clause[i] == 0) {
                            scons << inputIdx[i] << " ";
                        } else if (clause[i] == 1) {
                            scons << "-" << inputIdx[i] << " ";
                        }
                    } else if (i < inputIdx.size() + outputIdx.size()){
                        if (clause[i] == 0) {
                            scons << outputIdx[i - inputIdx.size()] << " ";
                        } else if (clause[i] == 1) {
                            scons << "-" << outputIdx[i - inputIdx.size()] << " ";
                        }
                    }
                }
                scons << "0\n";
                clauseCounter++;
            }
        }




    }
    scons.close();
}

void DiffSATcons::wLinear_2(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of branch ! " << std::endl;
    } else {
        PB2CNF pb2cnf;
        vector<int64_t> weights;
        vector< int32_t > literals;
        vector<vector<int32_t>> formula;
        int newBool = ACounter;
        ACounter++;
        for (int i = 0;i < inputIdx.size();i++) {
            weights.push_back(1);
            literals.push_back(inputIdx[i]);
            weights.push_back(1);
            literals.push_back(outputIdx[i]);
        }
        weights.push_back(-branchMin);
        literals.push_back(newBool);
        // branchMin*newbool <=
        ACounter = pb2cnf.encodeGeq(weights, literals, 0, formula, ACounter) + 1;
        for (const auto& clause : formula) {
            for (int32_t lit : clause) scons << lit << " ";
            scons << "0\n";
            clauseCounter++;
        }
        weights.pop_back();
        literals.pop_back();
        // <= branchMax
        ACounter = pb2cnf.encodeLeq(weights, literals, branchMax, formula, ACounter) + 1;
        for (const auto& clause : formula) {
            for (int32_t lit : clause) scons << lit << " ";
            scons << "0\n";
            clauseCounter++;
        }
        for (int i = 0;i < inputIdx.size();i++) {
            scons << -inputIdx[i] << " " << newBool << " 0\n";
            scons << -outputIdx[i] << " " << newBool << " 0\n";
            clauseCounter += 2;
        }

    }
    scons.close();
}

std::vector<std::vector<int>> DiffSATcons::generateCombinations(int n, int minOnes, int maxOnes) {
    std::vector<std::vector<int>> result;

    // 遍历所有可能的二进制组合
    for (int mask = 0; mask < (1 << n); ++mask) {
        int count = 0;
        // 计算当前组合中1的个数
        for (int i = 0; i < n; ++i) {
            if (mask & (1 << i)) {
                ++count;
            }
        }
        // 如果1的个数在[minOnes, maxOnes]范围内，则保存该组合
        if (count >= minOnes && count <= maxOnes) {
            std::vector<int> combination;
            for (int i = 0; i < n; ++i) {
                combination.push_back((mask >> i) & 1);
            }
            result.push_back(combination);
        }
    }

    return result;
}

// 生成满足条件的二进制组合
vector<vector<int>> DiffSATcons::generateCombinations_back(int n, int minOnes, int maxOnes) {
    vector<vector<int>> result;
    int half = n / 2; // 前半部分固定为 0，后半部分需要满足条件
    int totalCombinations = 1 << half; // 2^(n/2) 种可能

    // 遍历所有可能的后半部分组合
    for (int mask = 0; mask < totalCombinations; ++mask) {
        int count = 0;
        // 计算当前组合中1的个数
        for (int i = 0; i < n; ++i) {
            if (mask & (1 << i)) {
                ++count;
            }
        }
        // 检查 1 的个数是否在 [minOnes, maxOnes] 范围内
        if (count >= minOnes && count <= maxOnes) {
            vector<int> combination(n, 0); // 初始化全为 0
            // 设置后半部分的值
            for (int i = 0; i < half; ++i) {
                combination[half + i] = (mask >> i) & 1;
            }
            result.push_back(combination);
        }
    }

    return result;
}

// 生成满足条件的二进制组合
vector<vector<int>> DiffSATcons::generateCombinations_front(int n, int minOnes, int maxOnes) {
    vector<vector<int>> result;
    int half = n / 2; // 前半部分需要满足条件，后半部分固定为 0
    int totalCombinations = 1 << half; // 2^(n/2) 种可能

    // 遍历所有可能的前半部分组合
    for (int mask = 0; mask < totalCombinations; ++mask) {
        int count = 0;
        // 计算前半部分中 1 的个数
        for (int i = 0; i < half; ++i) {
            if (mask & (1 << i)) {
                ++count;
            }
        }
        // 检查 1 的个数是否在 [minOnes, maxOnes] 范围内
        if (count >= minOnes && count <= maxOnes) {
            vector<int> combination(n, 0); // 初始化全为 0
            // 设置前半部分的值
            for (int i = 0; i < half; ++i) {
                combination[i] = (mask >> i) & 1;
            }
            // 后半部分固定为 0，无需修改
            result.push_back(combination);
        }
    }

    return result;

}

void DiffSATcons::SequentialEncoding(std::string path, std::vector<int> &sbox_vector, std::vector<std::vector<int>> &auxiliary_var_u,
    int var_num, int cardinalitycons,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of sequentialEncoding ! " << std::endl;
    }else {
        int n = var_num;
        int k = cardinalitycons;
        std::vector<int> x = sbox_vector;
        std::vector<std::vector<int>> u = auxiliary_var_u;
        if (k > 0) {
            scons << "-" << x[0] << " " << u[0][0] << " 0\n";
            clauseCounter++;
            for (int j = 1;j < k;j++) {
                scons << "-" << u[0][j] << " 0\n";
                clauseCounter++;
            }
            for (int i = 1;i < n-1;i++) {
                scons << "-" << x[i] << " " << u[i][0] << " 0\n";
                clauseCounter++;
                scons << "-" << u[i-1][0] << " " << u[i][0] << " 0\n";
                clauseCounter++;
                scons << "-" << x[i] << " " << "-" << u[i-1][k-1] << " 0\n";
                clauseCounter++;
            }
            for (int j =1;j < k;j++) {
                for (int i = 1;i < n-1;i++) {
                    scons << "-" << x[i] << " " << "-" << u[i-1][j-1] << " " << u[i][j] << " 0\n";
                    clauseCounter++;
                    scons << "-" << u[i-1][j] << " " << u[i][j] << " 0\n";
                    clauseCounter++;
                }
            }
            scons << "-" << x[n-1] << " " << "-" << u[n-2][k-1] << " 0\n";
            clauseCounter++;
        }
        if (k == 0) {
            for (int i = 0;i < n;i++) {
                scons << "-" << x[i] << " 0\n";
                clauseCounter++;
            }
        }
    }
    scons.close();

}

void DiffSATcons::SequentialEncoding_incre(std::string path, std::vector<int> &sbox_vector, std::vector<std::vector<int>> &auxiliary_var_u,
    int var_num, int cardinalitycons,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of sequentialEncoding ! " << std::endl;
    }else {
        int n = var_num;
        int k = cardinalitycons;
        std::vector<int> x = sbox_vector;
        std::vector<std::vector<int>> u = auxiliary_var_u;
        if (k > 0) {
            scons << "-" << x[0] << " " << u[0][0] << " 0\n";
            clauseCounter++;
            scons  << x[0] << " " <<  "-" << u[0][0] << " 0\n";
            clauseCounter++;
            for (int j = 1;j < k;j++) {
                scons << "-" << u[0][j] << " 0\n";
                clauseCounter++;
            }
            for (int i = 1;i < n ;i++) {
                scons << "-" << x[i] << " " << u[i][0] << " 0\n";
                clauseCounter++;
                scons << "-" << u[i-1][0] << " " << u[i][0] << " 0\n";
                clauseCounter++;

                scons << u[i-1][0] << " " << x[i] << " -" << u[i][0] << " 0\n";
                clauseCounter++;

                scons << "-" << x[i] << " " << "-" << u[i-1][k-1] << " 0\n";
                clauseCounter++;
            }
            for (int j =1;j < k;j++) {
                for (int i = 1;i < n ;i++) {
                    scons << "-" << x[i] << " " << "-" << u[i-1][j-1] << " " << u[i][j] << " 0\n";
                    clauseCounter++;
                    scons << "-" << u[i-1][j] << " " << u[i][j] << " 0\n";
                    clauseCounter++;

                    scons << x[i] << " "  << u[i-1][j] << " -" << u[i][j] << " 0\n";
                    clauseCounter++;
                    scons << u[i-1][j] << " "  << u[i-1][j-1] << " -" << u[i][j] << " 0\n";
                    clauseCounter++;
                }
            }
            /*scons << "-" << x[n-1] << " " << "-" << u[n-2][k-1] << " 0\n";
            clauseCounter++;*/
        }
        if (k == 0) {
            for (int i = 0;i < n;i++) {
                scons << "-" << x[i] << " 0\n";
                clauseCounter++;
            }
        }
    }
    scons.close();

}

void DiffSATcons::SequentialEncoding_least(std::string path, std::vector<int> &sbox_vector, std::vector<std::vector<int>> &auxiliary_var_u,
    int var_num, int cardinalitycons,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of sequentialEncoding ! " << std::endl;
    }else {
        int n = var_num;
        int k = n - cardinalitycons;
        std::vector<int> x = sbox_vector;
        std::vector<std::vector<int>> u = auxiliary_var_u;
        if (k > 0) {
            scons  << x[0] << " " << u[0][0] << " 0\n";
            clauseCounter++;
            for (int j = 1;j < k;j++) {
                scons << "-" << u[0][j] << " 0\n";
                clauseCounter++;
            }
            for (int i = 1;i < n-1;i++) {
                scons << x[i] << " " << u[i][0] << " 0\n";
                clauseCounter++;
                scons << "-" << u[i-1][0] << " " << u[i][0] << " 0\n";
                clauseCounter++;
                scons << x[i] << " " << "-" << u[i-1][k-1] << " 0\n";
                clauseCounter++;
            }
            for (int j =1;j < k;j++) {
                for (int i = 1;i < n-1;i++) {
                    scons << x[i] << " " << "-" << u[i-1][j-1] << " " << u[i][j] << " 0\n";
                    clauseCounter++;
                    scons << "-" << u[i-1][j] << " " << u[i][j] << " 0\n";
                    clauseCounter++;
                }
            }
            scons << x[n-1] << " " << "-" << u[n-2][k-1] << " 0\n";
            clauseCounter++;
        }
        if (k == 0) {
            for (int i = 0;i < n;i++) {
                scons  << x[i] << " 0\n";
                clauseCounter++;
            }
        }
    }
    scons.close();

}

void DiffSATcons::bXor(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bXOR ! " << std::endl;
    } else {
        scons << inputIdx1 << " " << inputIdx2 << " -" << outputIdx << " 0\n";
        scons << inputIdx1 << " -" << inputIdx2 << " " << outputIdx << " 0\n";
        scons << -inputIdx1 << " " << inputIdx2 << " " << outputIdx << " 0\n";
        scons << -inputIdx1 << " -" << inputIdx2 << " -" << outputIdx << " 0\n";
        clauseCounter += 4;
    }
    scons.close();
}


void DiffSATcons::bSbox(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, std::vector<std::vector<int>> sboxcnf,
    int &ACounter, std::vector<int>& AtoSbox, bool ifInjective,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {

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


        for (auto sboxc : sboxcnf) {
            for (int i = 0;i < sboxc.size();i++) {
                if (i < inputIdx.size()) {
                    if (sboxc[i] == 0) {
                        scons << "-" << inputIdx[i] << " ";
                    } else if (sboxc[i] == 1) {
                        scons << inputIdx[i] << " ";
                    }
                } else if (i < inputIdx.size() + outputIdx.size()){
                    if (sboxc[i] == 0) {
                        scons << "-" << outputIdx[i - inputIdx.size()] << " ";
                    } else if (sboxc[i] == 1) {
                        scons << outputIdx[i - inputIdx.size()] << " ";
                    }
                }
            }
            scons << "0\n";
            clauseCounter++;
        }
        scons.close();

    }

}

void DiffSATcons::n_xor(std::string path, std::vector<int> inputIdx, int outputIdx, int &xCounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wXOR ! " << std::endl;
    } else {
        int inputIdx1 = inputIdx[0];
        int inputIdx2 = inputIdx[1];
        int outputIdx_ = xCounter;

        bXor(path,inputIdx1,inputIdx2,outputIdx_,clauseCounter);

        xCounter++;

        for (int i = 2;i < inputIdx.size() - 1;i++) {
            inputIdx1 = outputIdx_;
            inputIdx2 = inputIdx[i];
            outputIdx_ = xCounter;
            bXor(path,inputIdx1,inputIdx2,outputIdx_,clauseCounter);
            xCounter++;
        }

        inputIdx1 = outputIdx_;
        inputIdx2 = inputIdx[inputIdx.size() - 1];
        bXor(path,inputIdx1,inputIdx2,outputIdx,clauseCounter);
    }
    scons.close();
}

void DiffSATcons::n_xor_2(std::string path, std::vector<int> inputIdx, int outputIdx, int &xCounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of n_XOR ! " << std::endl;
    } else {
        int n = inputIdx.size();
        std::vector<std::vector<int>> tuples = generateTuples(n);
        for (auto tuple : tuples) {
            for (int i = 0;i < tuple.size();i++) {
                if (i < inputIdx.size()) {
                    if (tuple[i] == 0) {
                        scons << inputIdx[i] << " ";
                    } else if (tuple[i] == 1) {
                        scons << "-" << inputIdx[i] << " ";
                    }
                } else {
                    if (tuple[i] == 0) {
                        scons << outputIdx << " ";
                    } else if (tuple[i] == 1) {
                        scons << "-" << outputIdx << " ";
                    }
                }
            }
            scons << "0\n";
            clauseCounter++;
        }

    }
    scons.close();
}

// 计算元组的异或结果
bool DiffSATcons::calculateXOR(const vector<int>& tuple) {
    int result = 0;
    for (int bit : tuple) {
        result ^= bit; // 异或运算
    }
    return result == 1;
}

// 生成所有满足条件的布尔变量元组
vector<vector<int>> DiffSATcons::generateTuples(int k) {
    vector<vector<int>> result;
    int totalTuples = 1 << (k + 1); // 2^(k+1) 种可能

    // 遍历所有可能的元组
    for (int mask = 0; mask < totalTuples; ++mask) {
        vector<int> tuple;
        // 将 mask 转换为二进制表示
        for (int i = 0; i <= k; ++i) {
            tuple.push_back((mask >> i) & 1);
        }
        // 检查异或结果是否为 1
        if (DiffSATcons::calculateXOR(tuple)) {
            result.push_back(tuple);
        }
    }

    return result;
}

void DiffSATcons::bMatrixEntry(std::string path, std::vector<std::vector<int>> inputIdx, std::vector<int> outputIdx,
    std::vector<std::vector<int>> eq_matrix, int rowcount,int &xCounter, int &clauseCounter) {


    std::vector<int> inputIdx_row;
    std::vector<int> vec_nxor;

    for (int i = 0;i < inputIdx.size();i++) {
        //reverse(inputIdx[i].begin(), inputIdx[i].end());
        for (int j = 0;j < inputIdx[i].size();j++) {
            inputIdx_row.push_back(inputIdx[i][j]);
        }
    }



    for (int i = 0;i < outputIdx.size();i++) {
        for (int j = 0;j < eq_matrix[rowcount + i].size();j++) {
            if (eq_matrix[rowcount + i][j] == 1) {
                vec_nxor.push_back(inputIdx_row[j]);
            }
        }
        n_xor_2(path,vec_nxor,outputIdx[i],xCounter,clauseCounter);
        vec_nxor.clear();

    }




}


void DiffSATcons::bAndOr(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bAndC1 ! " << std::endl;
    } else {
        scons << inputIdx1 << " " << inputIdx2 << " -" << outputIdx << " 0\n";
        clauseCounter++;
    }
    scons.close();
}

void DiffSATcons::bAdd(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, int &xCounter, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        int n = inputIdx1.size();
        bXor(path,inputIdx1[0],inputIdx2[0],outputIdx[0],clauseCounter);

        for (int i = 1;i < inputIdx1.size() - 1;i++) {
            scons << inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;
        }





    }
    scons.close();
}

void DiffSATcons::bAdd_dp(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, std::vector<int> &dp_weight, int &xCounter, int &clauseCounter) {
     std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        int n = inputIdx1.size();

        bXor(path,inputIdx1[0],inputIdx2[0],outputIdx[0],clauseCounter);

        for (int i = 1;i < inputIdx1.size() - 1;i++) {
            scons << inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " 0\n";
            clauseCounter++;
        }

        for (int i = 1;i <= inputIdx1.size() - 1;i++) {
            dp_weight.push_back(xCounter);

            scons << -inputIdx1[i-1] << " " << outputIdx[i-1] << " " << xCounter << " 0\n";
            scons << inputIdx2[i-1] << " -" << outputIdx[i-1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i-1] << " -" << inputIdx2[i-1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i-1] << " " << inputIdx2[i-1] << " " << outputIdx[i-1] << " -" << xCounter << " 0\n";
            scons << -inputIdx1[i-1] << " -" << inputIdx2[i-1] << " -" << outputIdx[i-1] << " -" << xCounter << " 0\n";

            clauseCounter += 5;
            xCounter++;
        }


    }
    scons.close();
}

void DiffSATcons::bAdd_dp_2(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, std::vector<int> &dp_weight, int &xCounter, int &clauseCounter) {
     std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        int n = inputIdx1.size();

        bXor(path,inputIdx1[n - 1],inputIdx2[n - 1],outputIdx[n - 1],clauseCounter);

        for (int i = 0;i < inputIdx1.size() - 1;i++) {
            dp_weight.push_back(xCounter);

            scons << -inputIdx1[i+1] << " " << outputIdx[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx2[i+1] << " -" << outputIdx[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " -" << xCounter << " 0\n";
            scons << -inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " -" << xCounter << " 0\n";

            clauseCounter += 5;

            scons << inputIdx2[i] << " -" << xCounter + 1 << " " << xCounter << " 0\n";
            scons << -inputIdx2[i] << " " << xCounter + 1 << " " << xCounter << " 0\n";

            scons << inputIdx1[i+1] << " " << inputIdx2[i+1] << " -" << outputIdx[i+1] << " " << xCounter + 1 << " 0\n";
            scons << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " -" << xCounter + 1 << " 0\n";
            scons << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " " << outputIdx[i+1] << " " << xCounter + 1 << " 0\n";
            scons << -inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " " << xCounter + 1 << " 0\n";

            scons << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " -" << xCounter + 1 << " 0\n";
            scons << -inputIdx1[i+1] << " " << inputIdx2[i+1] << " -" << outputIdx[i+1] << " -" << xCounter + 1 << " 0\n";
            scons << -inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " " << xCounter + 1 << " 0\n";
            scons << -inputIdx1[i+1] << " -" << inputIdx2[i+1] << " " << outputIdx[i+1] << " -" << xCounter + 1 << " 0\n";

            clauseCounter += 10;
            xCounter += 2;

        }




    }
    scons.close();
}

void DiffSATcons::bSbox_dp(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, std::vector<std::vector<int>> sboxcnf,
     std::vector<int> sbox_weight_idx,int sbox_weight_num ,bool ifInjective,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {



        for (auto sboxc : sboxcnf) {
            for (int i = 0;i < sboxc.size();i++) {
                if (i < inputIdx.size()) {
                    if (sboxc[i] == 0) {
                        scons << "-" << inputIdx[i] << " ";
                    } else if (sboxc[i] == 1) {
                        scons << inputIdx[i] << " ";
                    }
                } else if (i < inputIdx.size() + outputIdx.size()){
                    if (sboxc[i] == 0) {
                        scons << "-" << outputIdx[i - inputIdx.size()] << " ";
                    } else if (sboxc[i] == 1) {
                        scons << outputIdx[i - inputIdx.size()] << " ";
                    }
                } else {
                    if (sboxc[i] == 0) {
                        scons << "-" << sbox_weight_idx[i - inputIdx.size() - outputIdx.size()] << " ";
                    } else if (sboxc[i] == 1) {
                        scons << sbox_weight_idx[i - inputIdx.size() - outputIdx.size()] << " ";
                    }
                }
            }
            scons << "0\n";
            clauseCounter++;
        }
        scons.close();

    }

}


void DiffSATcons::bAndOr_dp(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int weight_idx, int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bAndC1 ! " << std::endl;
    } else {
        scons << -inputIdx1 << " " << weight_idx << " 0\n";
        scons << -inputIdx2 << " " << weight_idx << " 0\n";
        scons << -outputIdx << " " << weight_idx << " 0\n";
        scons << inputIdx1 << " " << inputIdx2 << " " << -weight_idx << " 0\n";
    }
    clauseCounter += 4;
    scons.close();
}
