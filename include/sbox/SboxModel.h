//
// Created by Septi on 8/29/2022.
//

#ifndef EASYBC_SBOXMODEL_H
#define EASYBC_SBOXMODEL_H

#include <cassert>
#include <utility>
#include <cmath>
#include <bitset>
#include "SboxExtC.h"

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <filesystem>
#include <map>

namespace fs = std::filesystem;

class SboxM {

private:
    std::string name_;
    std::vector<int> sbox_;
    std::string mode_;
    std::string method_;

    int ddtInputSize_;
    int ddtOutputSize_;
    int sboxInputSize_;
    int sboxOutputSize_;

    int ddtProbNum_{};
    std::vector<int> ddtProb_{};
    std::vector<float> extWeighted_{};
    std::unordered_map<std::string, std::string> ddtProbEncode_;

    std::string path_ = std::string(DPATH) + "sbox/";
    std::string ddtPath_{}, latPath_{}, arxPath_{};

    std::string cnfPath;
    std::string impossPath;
    std::vector<std::vector<int>> sboxCnf;

    std::vector<std::string> impossPm_;
    std::vector<std::string> possPm_;

    std::vector<std::string> possPm_cnf;
    std::vector<std::string> impossPm_cnf;
    //权重数量
    int weightnum_cnf = 0;

    // split-count (SAT DC, ported from NewEasyBClin):
    // integer part of -log2(p) in unary bits + one flag bit per distinct non-zero fractional part.
    // Physical weight = sum(cnfWeights_[i] * bit[i]) / cnfWeightScale_.
    int splitPrecision_ = -1;           // < 0: split-count disabled
    int cnfWeightScale_ = 1;
    bool cnfApproximate_ = false;       // some DDT count is not a power of two
    std::vector<int> cnfWeights_;
    std::map<int, std::string> splitCode_; // non-zero DDT count -> probability bits

    std::string sageInPath_;
    std::string sageOutPath_;
    std::vector<std::vector<int>> sageIneqs_;

    int sboxMDP;

public:
    SboxM(std::string name, std::vector<int> sbox, std::string mode);
    SboxM(std::string name, std::vector<int> sbox, std::string mode,std::string method);
    // splitPrecision >= 0 enables the split-count encoding for SAT DC models.
    SboxM(std::string name, std::vector<int> sbox, std::string mode, std::string method, int splitPrecision);
    SboxM(std::string name, std::string mode);

    void ddt_gen();
    void lat_gen();
    static int binCounter1(int input);

    void get_ext();
    void pattern_ext();
    void sage_ext();

    void arxDiff();
    void arxLinear();
    void arxSageGen();

    void trueTableGen();

    void possBintoHex();

    void sbox_cnf_red();


    void sbox_cnf_red_2();

    void split_count_encoding();

    void set_name(std::string name) { this->name_ = name;}
    std::string get_name() {return name_;}
    std::string get_ddt() {return ddtPath_;}
    std::string get_lat() {return latPath_;}
    std::string get_path() {return path_;}
    std::string get_mode() {return mode_;}
    int get_sbox_len() {return int(log2(sbox_.size()));}
    std::vector<std::string> get_poss() {return possPm_;}
    std::vector<std::string> get_imposs() {return impossPm_;}
    std::vector<std::vector<int>> get_sage_ineqs() {return sageIneqs_;}
    int get_dim() {return possPm_[0].size() + 1;}
    int get_ext_len() {return ddtProbNum_;}

    std::vector<std::vector<int>> get_sboxCnf(){return sboxCnf;}
    int get_weightnum_cnf() {return weightnum_cnf;}

    bool is_split_count() const {return splitPrecision_ >= 0;}
    std::vector<int> get_cnf_weights() {return cnfWeights_;}
    int get_cnf_weight_scale() const {return cnfWeightScale_;}
    bool get_cnf_approximate() const {return cnfApproximate_;}
    std::map<int, std::string> get_split_codes() {return splitCode_;}


    float getSboxMDP() {
        std::sort(ddtProb_.rbegin(), ddtProb_.rend());
        int maxProb = ddtProb_[1];
        float rtn = -log2(maxProb / pow(2, sqrt(sbox_.size())));
        return  rtn;
    }

    bool isAllZeros(const std::string& str) {
        // 如果字符串为空，直接返回 false
        if (str.empty()) {
            return false;
        }

        // 遍历字符串中的每个字符
        for (char ch : str) {
            if (ch != '0') {
                return false; // 如果发现一个字符不是 '0'，返回 false
            }
        }

        return true; // 所有字符都是 '0'，返回 true
    }

    std::vector<int> get_extWeighted() {
        std::vector<int> rtn;
        std::vector<float> temp = extWeighted_;
        while (true) {
            int times = 10, counter = 0;
            bool allInt = false;
            for (auto &weight : temp) {
                if (weight - int(weight) == 0) {
                    counter++;
                }
            }
            if (counter == extWeighted_.size())
                break;
        }
        for (auto item : temp) {
            rtn.push_back(int(item));
        }
        return rtn;
    }

    std::string find_matching_file(const std::string& directory) {
        int min_number = INT_MAX; // 用于记录最小的整数
        std::string result;       // 用于存储最终结果的完整路径

        for (const auto& entry : fs::directory_iterator(directory)) {
            if (entry.is_regular_file()) {
                std::string filename = entry.path().filename().string();

                // 检查文件名是否以 "cnf." 开头，且不以 ".source" 结尾
                if (filename.find("cnf.") == 0 &&
                    filename.size() >= 5 && // 确保文件名长度足够（至少 "cnf.x"）
                    (filename.size() < 8 || filename.substr(filename.size() - 7) != ".source")) {

                    // 提取 "cnf." 之后的部分
                    std::string number_part = filename.substr(4); // 去掉 "cnf."
                    size_t dot_pos = number_part.find('.');       // 查找第一个 '.' 的位置
                    if (dot_pos != std::string::npos) {
                        number_part = number_part.substr(0, dot_pos); // 去掉后缀部分
                    }

                    // 尝试将剩余部分解析为整数
                    try {
                        int current_number = std::stoi(number_part);
                        // 如果当前整数更小，则更新结果
                        if (current_number < min_number) {
                            min_number = current_number;
                            result = entry.path().string();
                        }
                    } catch (const std::invalid_argument&) {
                        // 如果无法解析为整数，则忽略该文件
                        continue;
                    }
                    }
            }
        }

        return result; // 返回最小整数对应的文件路径，如果没有找到则返回空字符串
    }



    /*std::string find_matching_file(const std::string& directory, const std::string& pattern) {
        for (const auto& entry : std::filesystem::directory_iterator(directory)) {
            if (entry.is_regular_file()) {
                std::string filename = entry.path().filename().string();
                // 检查文件名是否以 .opt 结尾，且不以 .opt.source 结尾
                if (filename.find(pattern) != std::string::npos &&
                    filename.size() >= 4 && // 确保文件名长度足够
                    filename.substr(filename.size() - 4) == ".opt" && // 以 .opt 结尾
                    (filename.size() < 12 || filename.substr(filename.size() - 12) != ".opt.source")) { // 不以 .opt.source 结尾
                    return entry.path().string(); // 返回文件的完整路径
                    }
            }
        }
        return ""; // 如果没有找到匹配的文件，返回空字符串
    }*/

    // 读取文件并生成 red_cnf
    std::vector<std::vector<int>> read_and_generate_red_cnf(const std::string& filename, int size) {
        std::ifstream inputFile(filename);
        if (!inputFile.is_open()) {
            std::cerr << "Failed to open file: " << filename << std::endl;
            return {};
        }

        // 读取第一行，获取外层数组大小
        int outer_size;
        inputFile >> outer_size;

        // 初始化 red_cnf
        std::vector<std::vector<int>> red_cnf(outer_size, std::vector<int>(size, 2));

        // 跳过第一行后的空行
        std::string line;
        std::getline(inputFile, line); // 读取第一行的剩余部分（如果有）

        // 从第二行开始读取文件
        int row = 0;
        while (std::getline(inputFile, line)) {
            if (line.empty()) continue; // 跳过空行

            std::istringstream iss(line);
            int value;
            while (iss >> value) {
                int index = abs(value) - 1; // 转换为 0-based 索引
                if (index >= 0 && index < size) {
                    red_cnf[row][index] = (value > 0) ? 1 : 0;
                } else {
                    std::cerr << "Invalid index: " << index << " (value: " << value << ")" << std::endl;
                }
            }
            row++;
        }

        inputFile.close();
        return red_cnf;
    }

    // 函数：将二进制行转换为CNF子句
    std::string binaryToCNF(const std::string &binaryLine) {
        std::stringstream cnfClause;
        for (size_t i = 0; i < binaryLine.length(); ++i) {
            char bit = binaryLine[i];
            int variable = i + 1; // 变量编号从1开始
            if (bit == '1') {
                cnfClause << "-" << variable << " ";
            } else if (bit == '0') {
                cnfClause << variable << " ";
            } else {
                std::cerr << "Error: Invalid character in binary line: " << bit << std::endl;
                exit(1);
            }
        }
        cnfClause << "0"; // 子句以0结尾
        return cnfClause.str();
    }

    std::vector<std::vector<int>> read_and_generate_red_cnf_2(const std::string& filename, int size) {
        std::ifstream inputFile(filename);


        // 跳过文件头
        std::string line;
        while (getline(inputFile, line)) {
            if (line.empty() || line[0] == 'c') {
                continue; // 跳过注释行和空行
            }
            if (line[0] == 'p') {
                break; // 找到文件头行
            }
        }

        // 解析文件头
        std::istringstream headerStream(line);
        std::string temp;
        int numVariables, numClauses;
        headerStream >> temp >> temp >> numVariables >> numClauses;

        // 初始化 red_cnf
        std::vector<std::vector<int>> red_cnf(numClauses, std::vector<int>(size, 2));

        // 读取子句
        int row = 0;
        while (getline(inputFile, line)) {
            if (line.empty() || line[0] == 'c') {
                continue; // 跳过注释行和空行
            }

            std::istringstream iss(line);
            int value;
            while (iss >> value) {
                if (value == 0) {
                    break; // 子句以 0 结尾
                }
                int index = abs(value) - 1; // 转换为 0-based 索引
                if (index >= 0 && index < size) {
                    red_cnf[row][index] = (value > 0) ? 1 : 0;
                } else {
                    std::cerr << "Invalid index: " << index << " (value: " << value << ")" << std::endl;
                }
            }
            row++;
        }

        inputFile.close();
        return red_cnf;
    }
};

#endif //EASYBC_SBOXMODEL_H
