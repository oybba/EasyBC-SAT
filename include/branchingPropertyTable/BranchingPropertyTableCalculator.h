//
// Created by SDSC\202100300281 on 25-3-23.
//

#ifndef BranchingPropertyTableCalculator_H
#define BranchingPropertyTableCalculator_H

// #include "fstream"
// #include "vector"
// #include "cmath"
// #include "string"
// #include "iomanip"


#include <iostream>
#include <fstream>
#include <map>
#include <vector>
#include <cmath>
#include <string>
#include <iomanip>
#include "setup.h"
#include "utilities.h"
#include <bitset>

//直接从文件中读取，不用设置参数了
class BPTCalculator {

private:
    int m; // GF(2^m)中的m值
    int t; // 分支属性表的大小 (t×t)
    std::vector<std::vector<int>> M; // 列混合矩阵
    std::vector<std::vector<int>> ffmAdditionTable; // 有限域加法表 可以中异或代替
    std::vector<std::vector<int>> ffmMultiplicationTable; // 有限域乘法表
    // std::string BPTPath_ = "../data/BPT/"+cipherName+"/"; // 分支特性表输出路径
    std::string BPTPath ;
    std::string Path=  std::string(DPATH) + "BPT/";


    //最终得到的整数近似BPT
    std::vector<std::vector<int>>BPT;

    std::string sageInPath_;
    std::string sageOutPath_;

    //得到生成的不等式，这个应该作为参数传给trunc
    std::vector<std::vector<int>> sageIneqs_;
    std::vector<std::string> impossPm_;
    std::vector<std::string> possPm_;

    //每个P对应的权重值 为什么float？改成int好了
    std::vector<int> extWeighted_{};
    std::string name_;
    bool isMDS;


public:

    // 构造函数
    //因为读取到的ffm和M都是一维矩阵,所以这里先设成一位,再在构造函数中改回来
    BPTCalculator(
        std::string name,
        const std::vector<int>& Matrix,
        // const std::vector<std::vector<int>>& addTable,
         const std::vector<int>& FFm
         // ,const std::string& BPTFileName
    );
    // const std::vector<int>& Matrix, const std::vector<int>& FFm

    // 析构函数
    // ~BPTCalculator();

    // 有限域乘法
    int gf_multiply(int a, int b) const;

    // 有限域加法 可以直接换成异或
    int gf_add(int a, int b) const;

    // 混合列运算 - 矩阵乘向量
    std::vector<int> mixColumn(const std::vector< int>& input) const;

    // 截断函数: 将非零元素转换为1 (Tr函数)
    std::vector<int> truncate(std::vector<int> input) const;

    // 将二进制列表转换为十进制数
    int binaryToDecimal(const std::vector<int>& bits) const;

    // 将十进制数转换为t位二进制向量
    std::vector<int> decimalToBinary(int num, int bits = 0) const;

    // 针对固定输入模式计算分支特性
    std::vector<double> calculateForInputPattern(int inputPattern) const;


    std::vector<std::vector<int>> MDSBPBT(int numPatterns);
    
    // 递归生成所有可能的输入组合
    void generateInputCombinations(
        const std::vector<int>& pattern,
        std::vector<int> current,
        size_t pos,
        int maxValue,
        std::vector<std::vector<int>>& result
    ) const;

    // 计算完整的分支特性表
    void calculateBranchingTable(bool isInteger);

    //计算最接近2的整数值
    // int nearest_power_of_2(double value) {
    //     if (value <= 1) {
    //         return 1;
    //     }
    //
    //     int lower_power = pow(2, floor(log2(value)));
    //     int upper_power = pow(2, ceil(log2(value)));
    //
    //     if (value - lower_power < upper_power - value) {
    //         return lower_power;
    //     } else {
    //         return upper_power;
    //     }
    // }
    int nearest_power_of_2(double value);

    //生成sage的输入形式：
    //得到可能和不可能的模式 poss和imposs
    //概率咋建模？
    void sage_inGen();
    void sage_ext();

std::vector<std::vector<int>> sage_ineqs() const
    {
        return this->sageIneqs_;
    }

std::vector<int> ext_weighted() const
    {
        return this->extWeighted_;
    }
    std::vector<std::string> get_poss() {return possPm_;}
    std::vector<std::string> get_imposs() {return impossPm_;}
    std::string get_path() {return Path;}
    std::string get_name() {return name_;}
    int get_dim() {return possPm_[0].size() + 1;}
};

//突然发现可以用11编码概率12，那这个先不管
static std::unordered_map<std::string, std::string> cipherMDSMap
        {{"KLEIN","MDS"}, {"Piccolo", "MDS"}, {"SKINNY64", "nonMDS"},
         {"CRAFT", "nonMDS"},{"Midori64","nonMDS"}};




#endif //BranchingPropertyTableCalculator_H
