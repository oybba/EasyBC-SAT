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

void DiffSATcons::wLinear_3(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of branch ! " << std::endl;
    } else {
        using namespace PBLib;
        PBConfig config = make_shared< PBConfigClass >();
        VectorClauseDatabase formula(config);
        PB2CNF pb2cnf(config);
        int newBool = ACounter;
        ACounter++;
        AuxVarManager auxvars(ACounter);
        vector< WeightedLit > literals;
        for (int i = 0;i < inputIdx.size();i++) {
            literals.push_back(WeightedLit(inputIdx[i],1));
            literals.push_back(WeightedLit(outputIdx[i],1));
        }
        IncPBConstraint constraint(literals, BOTH, branchMax, branchMin);
        constraint.addConditional(newBool);
        pb2cnf.encodeIncInital(constraint, formula, auxvars);
        ACounter = auxvars.getVariable();
        for (const auto& clause : formula.getClauses()) {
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

void DiffSATcons::wLinear_4(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter,int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of branch ! " << std::endl;
    } else {
        vector<int> weights;
        vector<int> literals;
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
        SequentialWeightEncodingGEQ(path,literals,weights,literals.size(),0,ACounter,clauseCounter);
        weights.pop_back();
        literals.pop_back();
        // <= branchMax
        SequentialWeightEncoding(path,literals,weights,literals.size(),branchMax,ACounter,clauseCounter);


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

//SWC
void DiffSATcons::SequentialWeightEncoding(
    std::string path,
    std::vector<int> &sbox_vector,
    std::vector<int> &weight_vector,
    int var_num,
    int bound_k,
    int &xCounter,
    int &clauseCounter) {

    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of SequentialWeightEncoding ! " << std::endl;
    } else {
        int n = var_num;
        int k = bound_k;
        std::vector<int> x = sbox_vector;
        std::vector<int> w = weight_vector;

        // 在函数内部生成辅助变量矩阵 s，大小为 (n-1) * k
        std::vector<std::vector<int>> s;
        for (int i = 0; i < n - 1; i++) {
            s.push_back(std::vector<int>());
            for (int j = 0; j < k; j++) {
                s[i].push_back(xCounter);
                xCounter++;
            }
        }

        if (k == 0) {
            for (int i = 0; i < n; i++) {
                scons << "-" << x[i] << " 0\n";
                clauseCounter++;
            }
            return;
        }

        // i = 1，对应论文第 (2)
        for (int j = 0; j < w[0] && j < k; j++) {
            scons << "-" << x[0] << " " << s[0][j] << " 0\n";
            clauseCounter++;
        }

        // 2 <= i < n，对应论文第 (1)(2)(3)(4)
        for (int i = 1; i < n - 1; i++) {
            // (1)
            for (int j = 0; j < k; j++) {
                scons << "-" << s[i - 1][j] << " " << s[i][j] << " 0\n";
                clauseCounter++;
            }

            // (2)
            for (int j = 0; j < w[i] && j < k; j++) {
                scons << "-" << x[i] << " " << s[i][j] << " 0\n";
                clauseCounter++;
            }

            // (3)
            for (int j = 0; j < k - w[i]; j++) {
                scons << "-" << s[i - 1][j] << " " << "-" << x[i] << " " << s[i][j + w[i]] << " 0\n";
                clauseCounter++;
            }

            // (4)
            if (w[i] <= k) {
                scons << "-" << s[i - 1][k - w[i]] << " " << "-" << x[i] << " 0\n";
                clauseCounter++;
            }
        }

        // i = n，对应论文第 (4)，注意这里有等号
        if (n >= 2 && w[n - 1] <= k) {
            scons << "-" << s[n - 2][k - w[n - 1]] << " " << "-" << x[n - 1] << " 0\n";
            clauseCounter++;
        }
    }
    scons.close();
}




void DiffSATcons::SequentialWeightEncodingGEQ(
    std::string path,
    std::vector<int> &sbox_vector,
    std::vector<int> &weight_vector,
    int var_num,
    int bound_k,
    int &xCounter,
    int &clauseCounter) {

    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of SequentialWeightEncodingGEQ ! " << std::endl;
        return;
    }

    // 原始约束：
    //     sum_i weight_vector[i] * x_i >= bound_k
    //
    // 第一步：消去负权
    // 若 a_i < 0，则 a_i * x_i = -|a_i| + |a_i| * (~x_i)
    // 所以右端要加上 |a_i|，左边改成正权的补文字
    //
    // 得到：
    //     sum_i w'_i * lit_i >= rhs
    // 其中 w'_i > 0，lit_i 是文字（x_i 或 ~x_i）
    //
    // 第二步：把 >= 转成 <=
    //     sum_i w'_i * lit_i >= rhs
    // <=> sum_i w'_i * (~lit_i) <= W - rhs
    // 其中 W = sum_i w'_i
    //
    // 然后对这个 <= 约束直接套标准 SWC。

    if (var_num <= 0) {
        // 空约束：0 >= bound_k
        if (0 < bound_k) {
            scons << "0\n";   // unsat
            clauseCounter++;
        }
        scons.close();
        return;
    }

    // 规范化后的 ">= 正权文字约束"
    std::vector<int> norm_lit;   // 文字：正数表示 x，负数表示 ~x
    std::vector<int> norm_w;     // 正权
    int rhs_geq = bound_k;

    for (int i = 0; i < var_num; i++) {
        int xi = sbox_vector[i];
        int ai = weight_vector[i];

        if (ai > 0) {
            norm_lit.push_back(xi);     // x_i
            norm_w.push_back(ai);
        } else if (ai < 0) {
            norm_lit.push_back(-xi);    // ~x_i
            norm_w.push_back(-ai);      // |a_i|
            rhs_geq += (-ai);
        } else {
            // ai == 0，忽略
        }
    }

    // 规范化后左边权重总和
    int totalW = 0;
    for (int wi : norm_w) totalW += wi;

    // 边界情况：
    // sum w_i * lit_i >= rhs_geq, 且左边取值范围 [0, totalW]
    if (rhs_geq <= 0) {
        // 恒真，不需要加子句
        scons.close();
        return;
    }
    if (rhs_geq > totalW) {
        // 恒假，输出空子句
        scons << "0\n";
        clauseCounter++;
        scons.close();
        return;
    }

    // 转成 <=
    // sum w_i * (~lit_i) <= totalW - rhs_geq
    int k = totalW - rhs_geq;

    std::vector<int> x;  // 这里的 x 实际上是“输入文字”，可正可负
    std::vector<int> w;
    x.reserve(norm_lit.size());
    w.reserve(norm_w.size());

    for (size_t i = 0; i < norm_lit.size(); i++) {
        x.push_back(-norm_lit[i]);  // ~lit_i
        w.push_back(norm_w[i]);
    }

    // 再做一次 <= 约束的简化：
    // 若某项权重 > k，则该文字必须为 0（否则单独这一项就超界）
    // 对文字 L，要强制 L = false，就输出子句 (~L)，即整数 -L
    std::vector<int> x2;
    std::vector<int> w2;

    if (k < 0) {
        scons << "0\n";
        clauseCounter++;
        scons.close();
        return;
    }

    for (size_t i = 0; i < x.size(); i++) {
        if (w[i] <= 0) continue;

        if (w[i] > k) {
            // 强制该文字为 false
            scons << -x[i] << " 0\n";
            clauseCounter++;
        } else {
            x2.push_back(x[i]);
            w2.push_back(w[i]);
        }
    }

    x.swap(x2);
    w.swap(w2);

    int n = (int)x.size();

    // 若所有项都被删掉了
    if (n == 0) {
        scons.close();
        return;
    }

    // 若 k == 0，则所有剩余文字都必须为 false
    if (k == 0) {
        for (int i = 0; i < n; i++) {
            scons << -x[i] << " 0\n";
            clauseCounter++;
        }
        scons.close();
        return;
    }

    // 若 k >= sum(w)，约束恒真
    int remainSum = 0;
    for (int wi : w) remainSum += wi;
    if (k >= remainSum) {
        scons.close();
        return;
    }

    // 在这之后，保证：
    // 1 <= w[i] <= k
    // 0 < k < sum(w)

    // 生成辅助变量矩阵 s，大小为 (n-1) * k
    std::vector<std::vector<int>> s;
    for (int i = 0; i < n - 1; i++) {
        s.push_back(std::vector<int>());
        for (int j = 0; j < k; j++) {
            s[i].push_back(xCounter);
            xCounter++;
        }
    }

    // n == 1 时，不需要辅助变量；约束此前已经被简化完了
    // 因为如果 n==1 且 w[0] > k，会在上面的预处理中被强制为 false；
    // 若 w[0] <= k，则该 <= 约束恒成立。
    if (n == 1) {
        scons.close();
        return;
    }

    // i = 1，对应论文第 (2)
    for (int j = 0; j < w[0] && j < k; j++) {
        // (~x[0] v s[0][j])
        // 注意这里 x[0] 可能本身就是负文字，所以不能直接输出 "-" << x[0]
        scons << -x[0] << " " << s[0][j] << " 0\n";
        clauseCounter++;
    }

    // 2 <= i < n，对应论文第 (1)(2)(3)(4)
    for (int i = 1; i < n - 1; i++) {
        // (1): ~s[i-1][j] v s[i][j]
        for (int j = 0; j < k; j++) {
            scons << -s[i - 1][j] << " " << s[i][j] << " 0\n";
            clauseCounter++;
        }

        // (2): ~x[i] v s[i][j], 1 <= j <= w[i]
        for (int j = 0; j < w[i] && j < k; j++) {
            scons << -x[i] << " " << s[i][j] << " 0\n";
            clauseCounter++;
        }

        // (3): ~s[i-1][j] v ~x[i] v s[i][j + w[i]]
        for (int j = 0; j < k - w[i]; j++) {
            scons << -s[i - 1][j] << " " << -x[i] << " " << s[i][j + w[i]] << " 0\n";
            clauseCounter++;
        }

        // (4): ~s[i-1][k - w[i]] v ~x[i]
        if (w[i] <= k) {
            scons << -s[i - 1][k - w[i]] << " " << -x[i] << " 0\n";
            clauseCounter++;
        }
    }

    // i = n，对应论文第 (4)
    if (w[n - 1] <= k) {
        scons << -s[n - 2][k - w[n - 1]] << " " << -x[n - 1] << " 0\n";
        clauseCounter++;
    }

    scons.close();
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

//>=
void DiffSATcons::SequentialEncoding_least(std::string path,
                                     std::vector<int> &sbox_vector,
                                     int var_num,
                                     int cardinalitycons,
                                     int &xCounter,
                                     int &clauseCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of sequentialEncoding ! " << std::endl;
    }else {

        int n = var_num;
        int k = n - cardinalitycons;
        std::vector<int> x = sbox_vector;

        // 在函数内部生成辅助变量 u
        // u[i][j] 对应论文中的 s_{i+1, j+1}，规模为 (n-1) * k
        std::vector<std::vector<int>> u;
        if (k > 0) {
            u.resize(n - 1);
            for (int i = 0; i < n - 1; i++) {
                u[i].resize(k);
                for (int j = 0; j < k; j++) {
                    u[i][j] = xCounter;
                    xCounter++;
                }
            }
        }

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
        scons.close();
    }
}

void DiffSATcons::BoundingConditionCase1(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e2,
    int m,
    int &clauseCounter
) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of BoundingConditionCase1!" << std::endl;
        return;
    }

    int n = sbox_vector.size();

    if (e2 <= 0) {
        scons.close();
        return;
    }

    if (e2 > n) {
        e2 = n;
    }

    if (m < 0) {
        scons << "0\n";
        clauseCounter++;
        scons.close();
        return;
    }

    if (m == 0) {
        for (int i = 0; i < e2; ++i) {
            scons << "-" << sbox_vector[i] << " 0\n";
            clauseCounter++;
        }
        scons.close();
        return;
    }

    int k = auxiliary_var_u[0].size();

    if (m >= k) {
        scons.close();
        return;
    }




    // Case 1 要求 e1 = 0 且 e2 < n - 1

    // 论文 Case 1:
    // if x_i = 1 then s_{i-1,m-1} = 0, 1 <= i <= e2
    // CNF: -x_i OR -s_{i-1,m-1}
    for (int i = 1; i < e2; ++i) {
        scons << "-" << sbox_vector[i] << " "
              << "-" << auxiliary_var_u[i - 1][m - 1] << " 0\n";
        clauseCounter++;
    }

    scons.close();
}

void DiffSATcons::BoundingConditionCase3(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e1,
    int m,
    int k,
    int &clauseCounter
) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of BoundingConditionCase3!" << std::endl;
        return;
    }

    int n = sbox_vector.size();

    // Case3 要求 0 < e1 < n
    // 编码的是 sum_{e1}^{n-1} x_i <= m
    if (e1 <= 0 || e1 >= n) {
        scons.close();
        return;
    }

    // m < 0：后缀最多 -1 个 active，不可能满足
    if (m < 0) {
        scons << "0\n";
        clauseCounter++;
        scons.close();
        return;
    }

    // m == 0：后缀所有变量必须为 0
    // 避免 j + m - 1 = -1
    if (m == 0) {
        for (int i = e1; i < n; ++i) {
            scons << "-" << sbox_vector[i] << " 0\n";
            clauseCounter++;
        }
        scons.close();
        return;
    }



    // 第一组子句：
    // if s_{e1-1,j} = 0 then s_{n-2,j+m} = 0
    // CNF: s_{e1-1,j} OR -s_{n-2,j+m}
    for (int j = 0; j <= k - m - 1; ++j) {
        scons << auxiliary_var_u[e1 - 1][j] << " "
              << "-" << auxiliary_var_u[n - 2][j + m] << " 0\n";
        clauseCounter++;
    }

    // 第二组子句：
    // if s_{e1-1,j} = 0 and x_{n-1} = 1
    // then s_{n-2,j+m-1} = 0
    //
    // CNF: s_{e1-1,j} OR -x_{n-1} OR -s_{n-2,j+m-1}
    for (int j = 0; j <= k - m; ++j) {
        scons << auxiliary_var_u[e1 - 1][j] << " "
              << "-" << sbox_vector[n - 1] << " "
              << "-" << auxiliary_var_u[n - 2][j + m - 1] << " 0\n";
        clauseCounter++;
    }

    scons.close();
}

void DiffSATcons::BoundingConditionCase2(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e1,
    int e2,
    int m,
    int k,
    int &clauseCounter
) {
    std::ofstream scons(path, std::ios::app);
    if (!scons) {
        std::cout << "Wrong file path of BoundingConditionCase2!" << std::endl;
        return;
    }

    int n = sbox_vector.size();


    if (m < 0) {
        scons << "0\n";
        ++clauseCounter;
        scons.close();
        return;
    }

    // Case2 要求：
    // 0 < e1 < e2 < n
    // 这里 e2 是开区间右端，实际论文里的右端是 e2 - 1
    if (e1 <= 0 || e2 <= e1 || e2 >= n) {
        scons.close();
        return;
    }

    // 论文 Case2:
    // if s_{e1-1,j} = 0 then s_{e2-1,j+m} = 0
    // CNF: s_{e1-1,j} OR -s_{e2-1,j+m}
    for (int j = 0; j < k - m; ++j) {
        scons << auxiliary_var_u[e1 - 1][j] << " "
              << "-" << auxiliary_var_u[e2 - 1][j + m] << " 0\n";
        clauseCounter++;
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
        bXor(path,inputIdx1[n - 1],inputIdx2[n - 1],outputIdx[n - 1],clauseCounter);

        for (int i = 0;i < inputIdx1.size() - 1;i++) {
            scons << inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;
        }








    }
    scons.close();
}

void DiffSATcons::bAdd_dp(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, std::vector<int> &dp_weight, int &xCounter, int &clauseCounter,int &PCounter) {
     std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
       int n = inputIdx1.size();

        for (int i = 0;i < inputIdx1.size() - 1;i++) {
            scons << inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " " << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " " << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << inputIdx1[i] << " -" << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " " << inputIdx2[i] << " -" << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;

            scons << -inputIdx1[i] << " -" << inputIdx2[i] << " " << outputIdx[i]
            << " -" << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " 0\n";
            clauseCounter++;
        }

        bXor(path,inputIdx1[n - 1],inputIdx2[n - 1],outputIdx[n - 1],clauseCounter);

        for (int i = 0;i < inputIdx1.size() - 1;i++) {
            dp_weight.push_back(xCounter);
            PCounter++;
            scons << -inputIdx1[i+1] << " " << outputIdx[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx2[i+1] << " -" << outputIdx[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i+1] << " -" << inputIdx2[i+1] << " " << xCounter << " 0\n";
            scons << inputIdx1[i+1] << " " << inputIdx2[i+1] << " " << outputIdx[i+1] << " -" << xCounter << " 0\n";
            scons << -inputIdx1[i+1] << " -" << inputIdx2[i+1] << " -" << outputIdx[i+1] << " -" << xCounter << " 0\n";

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
