//
// Created by ROG on 2024/9/25.
//

#ifndef DIFFSATCONS_H
#define DIFFSATCONS_H

#include <fstream>
#include "istream"
#include "iostream"
#include "vector"
#include "string"
#include "pb2cnf.h"

namespace DiffSATcons {
    void wXor(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter);

    void wAndOr(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter);

    void wLinear(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter, int &clauseCounter);

    void n_wxor(std::string path, std::vector<int> inputIdx,int outputIdx, int &xCounter ,int &clauseCounter);

    void wLinear_2(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter, int &clauseCounter);

    void wLinear_3(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter, int &clauseCounter);

    void wLinear_4(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int branchMin, int branchMax,int &ACounter, int &clauseCounter);

    // 函数用于生成所有满足条件的二进制组合
    std::vector<std::vector<int>> generateCombinations(int n, int minOnes, int maxOnes);
    // 生成满足条件的二进制组合 后n位
    std::vector<std::vector<int>> generateCombinations_back(int n, int minOnes, int maxOnes);
    // 生成满足条件的二进制组合 前n位
    std::vector<std::vector<int>> generateCombinations_front(int n, int minOnes, int maxOnes);

    void branch(std::string path, int inputIdx, int outputIdx1, int outputIdx2, int &clauseCounter);

    void SequentialEncoding(std::string path,std::vector<int> &sbox_vector,std::vector<std::vector<int>> &auxiliary_var_u,
        int var_num,int cardinalitycons,int &clauseCounter);

    //SWC
    void SequentialWeightEncoding(
    std::string path,
    std::vector<int> &sbox_vector,
    std::vector<int> &weight_vector,
    int var_num,
    int bound_k,
    int &xCounter,
    int &clauseCounter);


    //SWC  >=
    void SequentialWeightEncodingGEQ(
    std::string path,
    std::vector<int> &sbox_vector,
    std::vector<int> &weight_vector,
    int var_num,
    int bound_k,
    int &xCounter,
    int &clauseCounter);

    void SequentialEncoding_incre(std::string path,std::vector<int> &sbox_vector,std::vector<std::vector<int>> &auxiliary_var_u,
        int var_num,int cardinalitycons,int &clauseCounter);

    void SequentialEncoding_least(std::string path,
                                     std::vector<int> &sbox_vector,
                                     int var_num,
                                     int cardinalitycons,
                                     int &xCounter,
                                     int &clauseCounter);

    void BoundingConditionCase1(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e2,
    int m,
    int &clauseCounter
    );

    void BoundingConditionCase3(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e1,
    int m,
    int k,
    int &clauseCounter
    );

    void BoundingConditionCase2(
    std::string path,
    const std::vector<int> &sbox_vector,
    const std::vector<std::vector<int>> &auxiliary_var_u,
    int e1,
    int e2,
    int m,
    int k,
    int &clauseCounter
    );

    void bXor(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter);

    void n_xor(std::string path, std::vector<int> inputIdx,int outputIdx, int &xCounter ,int &clauseCounter);

    void n_xor_2(std::string path, std::vector<int> inputIdx,int outputIdx, int &xCounter ,int &clauseCounter);

    // 计算元组的异或结果
    bool calculateXOR(const std::vector<int>& tuple);

    // 生成所有满足条件的布尔变量元组
    std::vector<std::vector<int>> generateTuples(int k);

    void bSbox(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                 std::vector<std::vector<int>> sboxcnf, int &ACounter, std::vector<int>& AtoSbox, bool ifInjective, int &clauseCounter);

    void bMatrixEntry(std::string path, std::vector<std::vector<int>> inputIdx, std::vector<int> outputIdx,
                         std::vector<std::vector<int>> eq_matrix, int rowcount,int &xCounter, int &clauseCounter);

    void bAndOr(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &clauseCounter);

    void bSbox_dp(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                 std::vector<std::vector<int>> sboxcnf,  std::vector<int> sbox_weight_idx, int sbox_weight_num, bool ifInjective, int &clauseCounter);

    void bAdd(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, int &xCounter, int &clauseCounter);

    void bAdd_dp(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, std::vector<int>& dp_weight,int &xCounter, int &clauseCounter,int &PCounter);

    void bAdd_dp_2(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx, std::vector<int>& dp_weight,int &xCounter, int &clauseCounter);

    void bAndOr_dp(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int weight_idx, int &clauseCounter);
}
#endif //DIFFSATCONS_H
