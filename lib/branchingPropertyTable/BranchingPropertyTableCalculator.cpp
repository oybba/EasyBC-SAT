//
// Created by SDSC\202100300281 on 25-3-23.
//

#include "branchingPropertyTable/BranchingPropertyTableCalculator.h"

//为什么这里原来会有头文件保护符啊真奇怪
extern std::map<std::string, std::vector<int>> allBox;
extern std::map<std::string, std::vector<int>> pboxM;
extern std::map<std::string, int> pboxMSize;
extern std::map<std::string, std::vector<int>> Ffm;
extern std::string cipherName;


//这里的遍历M和ffm,转为二位矩阵,直接根据师兄BranchNum的改就好
//好像师兄还实现了SMT的部分,先不管
//TODO:m是有限域GF(2^m),t是输入的x的一列的个数,感觉m要给出[跟输入有关],t呢?不确定
BPTCalculator::BPTCalculator(
    std::string name,
    //int tableSize,
    const std::vector<int>& Matrix,
    // const std::vector<std::vector<int>>& addTable,
     const std::vector<int>& FFm
) :name_(std::move(name)){
    //MC矩阵M,ffm乘法表的
    //分别为t和m  4 16
    int rowSizeM = int(sqrt(Matrix.size())), rowSizeF = int(sqrt(FFm.size())), rowCounter = 0;
    // 临时行向量
    std::vector<int> tempRow;
    //GF(2^m) 其中m是ffm乘法表rowSizeF的log(2)
    ////如果m=1，ffm乘法直接返回明文就可以了 ;不对，因为m还和明文的数量有关
    //得到的BPT表大小只和t有关，其中的数值范围和m有关
    this->t=rowSizeM;
    this->m=log2(rowSizeF);

    // 遍历 Matrix，将其转换为二维矩阵形式存储在 Matrix_ 中
    for (int i : Matrix) {
        tempRow.push_back(i);
        rowCounter++;
        if (rowCounter == rowSizeM) {
            this->M.push_back(tempRow);
            tempRow.clear();
            rowCounter = 0;
        }
    }

    // 遍历 FFm，将其转换为二维矩阵形式存储在 FFm_ 中
    for (int i : FFm) {
        tempRow.push_back(i);
        rowCounter++;
        if (rowCounter == rowSizeF) {
            this->ffmMultiplicationTable.push_back(tempRow);
            tempRow.clear();
            rowCounter = 0;
        }
    }
    //输出路径 这里加上了pboxM的名字，应该可以区分？
    this->Path=this->Path +cipherName+"/";
    //创建目录
    system(("mkdir -p ../data/BPT/"+cipherName).c_str());

    this->BPTPath = this->Path+name_+"_BPT.txt";
    //创建文件
    system(("touch " + this->BPTPath).c_str());



    // // 打开输出文件
    // BPTFile.open(BPTPath);
    // if (!BPTFile.is_open()) {
    //     std::cerr << "无法打开输出文件!" << std::endl;
    //     exit(1);
    // }

}


// 析构函数
// BPTCalculator::~BPTCalculator() {
//     // if (BPTFile.is_open()) {
//     //     BPTFile.close();
//     // }
// }

// 有限域乘法
int BPTCalculator::gf_multiply(int a, int b) const {
    if (m==1) return  b;//特殊处理m=1的情况，也就是直接返回明文
    else
        return this->ffmMultiplicationTable[a][b];
}

// 有限域加法 可以直接换成异或
int BPTCalculator::gf_add(int a, int b) const {
    // return ffmAdditionTable[a][b];
    return a ^ b; // 如果想使用异或代替表查询
}

// 混合列运算 - 矩阵乘向量
std::vector<int> BPTCalculator::mixColumn(const std::vector<int>& input) const {
    std::vector<int> result(t, 0);
    
    // 矩阵乘以向量运算
    for (int row = 0; row < t; ++row) {
        for (int col = 0; col < t; ++col) {
            int product = gf_multiply(M[row][col], input[col]);
            result[row] = gf_add(result[row], product);
        }
    }
    
    return result;
}

// 截断函数: 将非零元素转换为1 (Tr函数)
std::vector<int> BPTCalculator::truncate(std::vector<int> input) const {
    for (int i = 0; i < input.size(); i++) {
        if (input[i] > 0) {
            input[i] = 1;
        }
    }
    return input;
}

// 将二进制列表转换为十进制数
int BPTCalculator::binaryToDecimal(const std::vector<int>& bits) const {
    int result = 0;
    for (int i = 0; i < bits.size(); i++) {
        result = (result << 1) | bits[i];
    }
    return result;
}

// 将十进制数转换为t位二进制向量
std::vector<int> BPTCalculator::decimalToBinary(int num, int bits) const {
    if (bits == 0) bits = t;
    std::vector<int> result(bits, 0);
    for (int i = bits - 1; i >= 0; i--) {
        result[bits - 1 - i] = (num >> i) & 1;
    }
    return result;
}

int BPTCalculator::nearest_power_of_2(double value) {
    if (value <= 1) {
        return 1;
    }

    int counter=0;
    while (true)
    {
        int power =  counter*this->m;
        if (power - ceil(value)>=0) {
            break;
        }
        counter++;
    }

    double diff1= value - (counter-1)*this->m;
    double diff2= counter*this->m - value;
    if (diff1 < diff2) {
        return (counter-1)*this->m;
    }
    else {
        return counter*this->m;
    }


}


//根据汉明权重，得到对应的相等的二进制数个数的所有值，好像也用不到
// std::vector<std::vector<int>> getBinaryByHammingWeightArray(int t) {
//     // 初始化结果数组，大小为 t+1（因为 Hamming Weight 从 0 到 t）
//     std::vector<std::vector<int>> result(t + 1);
//
//     // 最大值为 2^t - 1
//     int maxValue = (1 << t) - 1;
//
//     // 遍历所有 t-bit 数值
//     for (int i = 0; i <= maxValue; ++i) {
//         // 计算当前数字的 Hamming Weight
//         int hammingWeight = __builtin_popcount(i); // GCC/Clang 内建函数，快速计算1的数量
//
//         // 将数字加入对应 Hamming Weight 的行
//         result[hammingWeight].push_back(i);
//     }
//
//     return result;
// }



// 针对固定输入模式计算分支特性
std::vector<double> BPTCalculator::calculateForInputPattern(int inputPattern) const {
    // 将输入模式转换为二进制 1->0001
    std::vector<int> binaryPattern = decimalToBinary(inputPattern);

    // 存储所有可能的混合列输出结果
    std::vector<std::vector<int>> mcOutputs;
    
    // 计算有多少个可能的输入组合
    int maxInputValues = pow(2, m) - 1; // 2^m - 1，最大的GF(2^m)元素值
    
    // 使用可变长度数组记录所有输入组合
    std::vector<std::vector<int>> allInputs;
    
    // 构造输入组合的辅助函数
    generateInputCombinations(binaryPattern, std::vector<int>(t, 0), 0, maxInputValues, allInputs);
    
    // 计算每个输入组合的混合列输出和截断结果
    for (const auto& input : allInputs) {
        std::vector<int> output = mixColumn(input);
        std::vector<int> truncatedOutput = truncate(output);
        mcOutputs.push_back(truncatedOutput);
    }
    
    // 统计每种输出模式的出现次数
    int numPossibleOutputs = 1 << t; // 2^t
    std::vector<int> outputCounts(numPossibleOutputs, 0);
    
    for (const auto& output : mcOutputs) {
        int outputIndex = binaryToDecimal(output);
        outputCounts[outputIndex]++;
    }
    
    // 计算概率分布
    std::vector<double> probabilities(numPossibleOutputs, -INFINITY);
    int totalOutputs = mcOutputs.size();
    
    for (int i = 0; i < numPossibleOutputs; i++) {
        if (outputCounts[i] > 0) {
            probabilities[i] = log2(static_cast<double>(outputCounts[i]) / totalOutputs);
        }
    }
    
    return probabilities;
}

// 递归生成所有可能的输入组合
void BPTCalculator::generateInputCombinations(
    const std::vector<int>& pattern,
    std::vector< int> current,
    size_t pos, 
     int maxValue,
    std::vector<std::vector< int>>& result
) const {
    // 递归基：达到向量末尾，添加当前组合到结果中
    if (pos == pattern.size()) {
        result.push_back(current);
        return;
    }
    
    // 如果该位模式是0，只能用0
    if (pattern[pos] == 0) {
        current[pos] = 0;
        generateInputCombinations(pattern, current, pos + 1, maxValue, result);
    }
    // 如果该位模式是1，可以是1到maxValue
    else {
        for (int i = 1; i <= maxValue; i++) {
            current[pos] = i;
            generateInputCombinations(pattern, current, pos + 1, maxValue, result);
        }
    }
}

std::vector<std::vector<int>> BPTCalculator::MDSBPBT(int numPatterns) {
    // 初始化 bpt 矩阵，大小为 numPatterns x numPatterns，初始值为 -1
    std::vector<std::vector<int>> bpt(numPatterns, std::vector<int>(numPatterns, -1));

    // 初始化 HwtoB，大小为 numPatterns，存储每个数字的汉明重量（Hamming Weight）
    std::vector<int> HwtoB(numPatterns, 0);//正确的初始化
    for (int i = 0; i < numPatterns; i++) {
        HwtoB[i] = __builtin_popcount(i);
    }

    // 遍历所有可能的 i 和 j
    for (int i = 0; i < numPatterns; i++) {
        for (int j = 0; j < numPatterns; j++) {
            // 计算 i 和 j 的汉明重量总和
            int hwSum = HwtoB[i] + HwtoB[j];

            // 根据条件填充 bpt 矩阵
            if (i == 0 && j == 0) {
                bpt[i][j] = 1;
            } else if (hwSum >= 1 && hwSum <= t) {
                bpt[i][j] = 0;
            } else if (hwSum >= t + 1) {
                bpt[i][j] = m * (t - HwtoB[j]);

                // 特殊处理：如果概率为 0，设置为 1
                if (bpt[i][j] == 0) {
                    bpt[i][j] = 1;
                }
            }
        }
    }

    return bpt;
}


// 计算完整的分支特性表
//如果是1 计算整数 ;如果是0 计算小数
void BPTCalculator::calculateBranchingTable(bool isInteger) {
    //这里应该是t吧  输入差分只有2^t?
    int numPatterns = 1 << t; // 2^t


    // 对每个可能的输入模式计算分支特性 这里都是log2后的小数
    //如果不是MDS矩阵或者m<=4
    if (m<=4)
    {
        std::vector<std::vector<double>> branchingTable_;
        for (int i = 0; i < numPatterns; i++) {
            branchingTable_.push_back(calculateForInputPattern(i));
        }

        std::ofstream f(BPTPath, std::ios::trunc);
        // 打印完整分支表
        // f << "\n完整分支特性表 (log2概率):\n" << std::endl;
        if (!isInteger)
        {
            for (int i = 0; i < numPatterns; i++) {
                // f << std::setw(2) << i << ": [";
                for (int j = 0; j < numPatterns; j++) {
                    if (branchingTable_[i][j] == -INFINITY) {
                        f << std::setw(3) << "-";
                    } else {
                        f << std::setw(3) << std::fixed << std::setprecision(3) << branchingTable_[i][j];
                    }

                    if (j < numPatterns - 1) f << ", ";
                }
                // f << "]" << std::endl;
                f <<  std::endl;
            }
        }
        else
        {
            const double epsilon = 1e-10;  // 根据精度需求调整
            //初始化BPT
            this->BPT.resize(numPatterns, std::vector<int>(numPatterns, 0));
            for (int i = 0; i < numPatterns; i++) {
                // f << std::setw(2) << i << ": [";
                for (int j = 0; j < numPatterns; j++) {
                    if (branchingTable_[i][j] == -INFINITY) {
                        f << std::setw(3) << "0";
                        this->BPT[i][j]=0;
                    }
                    else if (fabs(branchingTable_[i][j]) < epsilon)//判断是否为0,也就是是否一个输入只对应一个输出
                    {//那这里的概率不准确吧,算了整数本来就是不精确的
                        f << std::setw(3) << "1";
                        this->BPT[i][j]=1;
                    }
                    else{
                        this->BPT[i][j]= nearest_power_of_2(-branchingTable_[i][j]);
                        f << std::setw(3) << std::fixed << this->BPT[i][j];
                    }

                    if (j < numPatterns - 1) f << ", ";

                    // std::cout<<this->BPT[i][j]<<" ";
                }
                // f << "]" << std::endl;
                f <<  std::endl;
                // std::cout<<" \n";
            }
        }

        f.close();
    }



    // 对于AES的MDS矩阵，其中m=8，直接计算会卡死，所以这里直接根据公式计算PBPT
     if (m==8)
     {
         std::vector<std::vector<int>> branchingTable_=MDSBPBT(numPatterns);
         std::ofstream f(BPTPath, std::ios::trunc);
         //初始化BPT
         this->BPT.resize(numPatterns, std::vector<int>(numPatterns, 0));
         for (int i = 0; i < numPatterns; i++) {
             for (int j = 0; j < numPatterns; j++) {
                     this->BPT[i][j]= branchingTable_[i][j];
                     f << std::setw(3) << std::fixed << this->BPT[i][j];
                 if (j < numPatterns - 1) f << ", ";
             }
             f <<  std::endl;
         }
         f.close();
     }


}

//生成sage的输入形式：
//得到可能和不可能的模式 poss和imposs
//概率咋建模？
void BPTCalculator::sage_inGen()
{
    int numPatterns = 1 << t; // 2^t

    std::vector<std::string> impossP;
    std::vector<std::string> possP;

    sageInPath_=this->Path +"/sage/";
    system(("mkdir -p "+sageInPath_).c_str());
    sageInPath_+=cipherName+"sageIn.sage";
    system(("touch " + sageInPath_).c_str());

    sageOutPath_=this->Path +"/sage/";
    system(("mkdir -p "+sageOutPath_).c_str());
    sageOutPath_+=cipherName+"sageOut.txt";
    system(("touch " + sageOutPath_).c_str());

    //判断poss是否标记
    std::unordered_map<std::string, int> possT;

    //遍历BPT数组，生成imposs和poss
    for (int i=0;i<numPatterns;i++)
    {
        //bitset中的必须是编译时的常量，不能是运行时的变量
        //那定义一个足够长的常量就可以？
        std::bitset<BPT_LENGTH> xIdx = i;

        //得到可能的截断差分传播和概率
        //todo：自动化概率赋值
        for (int j=0;j<numPatterns;j++)
        {
            std::bitset<BPT_LENGTH> yIdx = j;
            if (this->BPT[i][j]>0)
            {
                std::string poss=xIdx.to_string().substr(BPT_LENGTH-t,t)+yIdx.to_string().substr(BPT_LENGTH-t,t);

                //添加一个MDS的判断 我觉得12可以用11表示概率啊

                // possP.push_back(decimalToBinary(i));
                //先写一个手动的，后面再想概率的自动化,minimize的时候会尽量选最小的，这里需要p1和p2两个变量
                //最后minimize的时候是p1+p2 最后根据得到的p1p2的结果计算概率吧
                if (m==4)
                {
                    if (this->BPT[i][j]==1)
                    {
                        poss+="00";
                    }
                    else if (this->BPT[i][j]==4)
                    {
                        poss+="10";
                    }
                    else if (this->BPT[i][j]==8)
                    {
                        poss+="01";
                    }
                    else if (this->BPT[i][j]==12)
                    {
                        poss+="11";
                    }

                    this->extWeighted_={1,2};
                }
                else if (m==8)
                    //1 8 16 24
                {
                    if (this->BPT[i][j]==1)
                    {
                        poss+="00";
                    }
                    else if (this->BPT[i][j]==8)
                    {
                        poss+="10";
                    }
                    else if (this->BPT[i][j]==16)
                    {
                        poss+="01";
                    }
                    else if (this->BPT[i][j]==24)
                    {
                        poss+="11";
                    }
                    this->extWeighted_={1,2};
                }

                possP.push_back(poss);
                possT[poss]=1;
            }
            else
            {
                //可以先不考虑对不可能的传播建模,是约简不等式会有用吗？
                //std::string imposs=xIdx.to_string().substr(BPT_LENGTH-t,t)+yIdx.to_string().substr(BPT_LENGTH-t,t);
                // impossP.push_back(decimalToBinary(i));
            }
        }
    }

    for (int i = 0; i < ((1 << (t*2) + extWeighted_.size())); i++){
        // 将每次迭代的整数 i 转换为二进制表示
        std::bitset<BPT_LENGTH * 2> enumer = i;
        //提取子字符串
        std::string imposs = enumer.to_string().substr(BPT_LENGTH * 2 - (t*2) - extWeighted_.size(),
                                                       (t*2) + extWeighted_.size());
        //如果可能的模式中不包含这个模式，那么将其添加到不可能的模式中，就是取补集
        if (possT[imposs] == 1)
            continue;
        else
            impossP.push_back(imposs);
    }

    //可能模式和不可能模式
    possPm_=possP;
    impossPm_ = impossP;

    //生成sageIn
    std::ofstream file_save;
    file_save.open(sageInPath_);
    file_save << "points = [";
    for (int i = 0; i < possP.size(); ++i){
        file_save << '[';
        for (int j = 0; j < possP[i].size(); ++j){
            if (j != possP[i].size() - 1)
                file_save << possP[i][j] << ", ";
            else
                file_save << possP[i][j];
        }
        if (i != possP.size() - 1)
            file_save << ']' << ',' << "\n";
        else
            file_save << ']';
    }
    file_save << ']' << '\n';

    //凸包：
    file_save << "poly = Polyhedron ( vertices = points)\n";
    file_save << "for l in poly.inequality_generator(): \n";
    file_save << "    print(l)\n";
    // 定义Python代码模板
//     const std::string python_template = R"PYTHON(
// dimension = len(points[0])
//
// # 为每一个排除的二进制点生成分离平面
// from itertools import product
// all_binary = list(product([0, 1], repeat=dimension))
// all_binary_points = [list(p) for p in all_binary]
// excluded_points = [p for p in all_binary_points if p not in points]
//
// # 直接方法：为每个排除点生成切平面
// inequalities = []
//
// for excluded_point in excluded_points:
//     # 方法1：使用1的位置
//     ones = [i for i in range(dimension) if excluded_point[i] == 1]
//     if ones:
//         # 约束: sum(x_i for i in ones) <= |ones| - 1
//         coef = [0] * dimension
//         for i in ones:
//             coef[i] = 1
//         rhs = len(ones) - 1
//
//         # 验证
//         if all(sum(coef[i] * p[i] for i in range(dimension)) <= rhs for p in points):
//             inequalities.append((coef, rhs))
//             continue
//
//     # 方法2：使用0的位置
//     zeros = [i for i in range(dimension) if excluded_point[i] == 0]
//     if zeros:
//         # 约束: sum(x_i for i in zeros) >= 1
//         # 等价于 -sum(x_i for i in zeros) <= -1
//         coef = [0] * dimension
//         for i in zeros:
//             coef[i] = -1
//         rhs = -1
//
//         # 验证
//         if all(sum(coef[i] * p[i] for i in range(dimension)) <= rhs for p in points):
//             inequalities.append((coef, rhs))
//             continue
//
//     # 方法3：一般切平面
//     # a·x <= b 其中 a[i] = 2*point[i] - 1
//     coef = [2*p - 1 for p in excluded_point]
//     dot_products = [sum(coef[i] * p[i] for i in range(dimension)) for p in points]
//     if dot_products:
//         rhs = max(dot_products)
//         # 验证
//         if sum(coef[i] * excluded_point[i] for i in range(dimension)) > rhs:
//             inequalities.append((coef, rhs))
//             continue
//
// # 以标准H表示格式打印
// for i, (coef, rhs) in enumerate(inequalities):
//     # 转换为 a·x + b >= 0 格式
//     std_coef = [-c for c in coef]
//     std_b = rhs
//     print(f"An inequality {i+1}: ({', '.join(str(c) for c in std_coef)}) x + {std_b} >= 0")
// )PYTHON";
//
//     // 将点集和Python代码模板一起写入文件
//     file_save << python_template;
    file_save.close();
}

void BPTCalculator::sage_ext() {
    //调用系统命令，执行sage命令，将输出重定向到文件中
    std::system((std::string("sage ") + this->sageInPath_ + " > " + this->sageOutPath_).c_str());
    std::ifstream file_extract;
    file_extract.open(this->sageOutPath_);
    std::string temp;
    while (getline(file_extract, temp)) {
        //存储提取的数据
        std::string tt = "";
        // 标志，用于指示当前字符是否在括号内。
        bool fl = false;
        for (auto i : temp) {
            if (i == '(')
                fl = true;
            else if (i == ')')
                fl = false;
            if (fl && i != '(' && i != ','){
                tt = tt + i;
            }
            else if (i == 'x') {
                // +还是-
                char sign = temp[temp.find(i) + 2];
                //数字 判断a有几位
                int a = temp.find(i) + 4;
                if (temp[a + 1] == ' ')
                    tt = tt + " " + sign + temp[a];
                else if (temp[a + 2] == ' ')
                    tt = tt + " " + sign + temp[a] + temp[a + 1];
                else if (temp[a + 3] == ' ')
                    tt = tt + " " + sign + temp[a] + temp[a + 1] + temp[a + 2];
                else if (temp[a + 4] == ' ')
                    tt = tt + " " + sign + temp[a] + temp[a + 1] + temp[a + 2] + temp[a + 3];
            }
        }
        std::vector<int> tiq;
        //按照空格分割，得到的最后一位是常数
        // An inequality (-1, -1, -1, -1, -1, 1, 0, 0) x + 4 >= 0
        //-1 -1 -1 -1 -1 1 0 0 4
        std::vector<std::string> ts = utilities::split(tt, " ");
        for (const auto& i : ts) {
            tiq.push_back(std::stoi(i));
        }
        //生成了sageIneqs不等式
        this->sageIneqs_.push_back(tiq);
    }
    file_extract.close();
}

