//
// Created by Septi on 12/14/2022.
//
#include "truncatedDifferentialBPT/TruncDiffBPTMILPcons.h"

void TruncDiffBPTMILPcons::wXorC1(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &dCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wXORc1 ! " << std::endl;
    } else {
        scons << "A" << inputIdx1 << " + A" << inputIdx2 << " + A" << outputIdx << " - 2 d" << dCounter << " >= 0\n";
        scons << "d" << dCounter << " - A" << inputIdx1 << " >= 0\n";
        scons << "d" << dCounter << " - A" << inputIdx2 << " >= 0\n";
        scons << "d" << dCounter << " - A" << outputIdx << " >= 0\n";
        dCounter++;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::wXorC2(std::string path, int inputIdx1, int inputIdx2, int outputIdx) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wXORc2 ! " << std::endl;
    } else {
        scons << "A" << inputIdx1 << " + A" << inputIdx2 << " - A" << outputIdx << " >= 0\n";
        scons << "A" << inputIdx1 << " - A" << inputIdx2 << " + A" << outputIdx << " >= 0\n";
        scons << "- A" << inputIdx1 << " + A" << inputIdx2 << " + A" << outputIdx << " >= 0\n";
    }
    scons.close();
}

//对于xor的概率建模，只有当出现xor抵消的时候概率为1(2^{-m})，其他都视为0
void TruncDiffBPTMILPcons::wXorC3(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &dCounter, int &xorPcounter) {
    std::ofstream scons(path, std::ios::app);
    //概率建模
    if (!scons){
        std::cout << "Wrong file path of wXORc3 ! " << std::endl;
    } else {
        scons << "A" << inputIdx1 << " + A" << inputIdx2 << " + A" << outputIdx << " - 2 d" << dCounter << " >= 0\n";
        scons << "d" << dCounter << " - A" << inputIdx1 << " >= 0\n";
        scons << "d" << dCounter << " - A" << inputIdx2 << " >= 0\n";
        scons << "d" << dCounter << " - A" << outputIdx << " >= 0\n";
        dCounter++;

        scons << "A" << inputIdx1 << " - xorP"<<xorPcounter<<" >= 0\n";
        scons << "A" << inputIdx2 << " - xorP"<<xorPcounter<<" >= 0\n";
        scons << "- A" << outputIdx << " - xorP"<<xorPcounter<<" >= -1\n";
        scons << "- A" << inputIdx1 << " - A" << inputIdx2 << " + A" << outputIdx << " + xorP"<<xorPcounter<<" >= -1\n";
        xorPcounter++;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::wAndOrC(std::string path, int inputIdx1, int inputIdx2, int outputIdx) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wAndOrC ! " << std::endl;
    } else {
        scons << "A" << inputIdx1 << " + A" << inputIdx2 << " - A" << outputIdx << " >= 0\n";
    }
    scons.close();
}

void TruncDiffBPTMILPcons::wLinearC1(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int &dCounter,
                             int branchMin, int branchMax) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wLinearC1 ! " << std::endl;
    } else {
        for (int i : inputIdx)
            scons << "A" << i << " + ";
        for (int i = 0; i < outputIdx.size(); ++i) {
            scons << "A" << outputIdx[i];
            if (i < outputIdx.size() - 1)
                scons << " + ";
        }
        scons << " - " << branchMin << " d" << dCounter << " >= 0\n";
        for (int i : inputIdx)
            scons << "A" << i << " + ";
        for (int i = 0; i < outputIdx.size(); ++i) {
            scons << "A" << outputIdx[i];
            if (i < outputIdx.size() - 1)
                scons << " + ";
        }
        scons << " <= " << branchMax << "\n";

        for (int i : inputIdx)
            scons << "d" << dCounter << " - A" << i << " >= 0\n";
        dCounter++;

        int omega = outputIdx.size();
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << omega << " A" << inputIdx[i] << " + ";
            else
                scons << omega << " A" << inputIdx[i];
        }
        for (auto i : outputIdx) {
            scons << " - A" << i;
        }
        scons << " >= 0\n";
    }
    scons.close();
}

void TruncDiffBPTMILPcons::wLinearC2(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int &dCounter,
                             int branchMin, int branchMax) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wLinearC2 ! " << std::endl;
    } else {
        for (int i : inputIdx)
            scons << "A" << i << " + ";
        for (int i = 0; i < outputIdx.size(); ++i) {
            scons << "A" << outputIdx[i];
            if (i < outputIdx.size() - 1)
                scons << " + ";
        }
        scons << " - " << branchMin << " d" << dCounter << " >= 0\n";
        for (int i : inputIdx)
            scons << "A" << i << " + ";
        for (int i = 0; i < outputIdx.size(); ++i) {
            scons << "A" << outputIdx[i];
            if (i < outputIdx.size() - 1)
                scons << " + ";
        }
        scons << " <= " << branchMax << "\n";

        int omega1 = inputIdx.size();
        scons << omega1 << " d" << dCounter;
        for (int i : inputIdx)
            scons << " - A" << i;
        scons << " >= 0\n";
        dCounter++;

        int omega2 = outputIdx.size();
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << omega2 << " A" << inputIdx[i] << " + ";
            else
                scons << omega2 << " A" << inputIdx[i];
        }
        for (auto i : outputIdx) {
            scons << " - A" << i;
        }
        scons << " >= 0\n";
    }
    scons.close();
}

//对MC进行建模，需要用到
void TruncDiffBPTMILPcons::wLinearBPT(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx, int &dCounter,
                             int branchMin, int branchMax,int &Pcounter,std::vector<std::vector<int>> ineqs, int extLen) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of wLinearC1 ! " << std::endl;
    } else {
        // for (int i : inputIdx)
        //     scons << "A" << i << " + ";
        // for (int i = 0; i < outputIdx.size(); ++i) {
        //     scons << "A" << outputIdx[i];
        //     if (i < outputIdx.size() - 1)
        //         scons << " + ";
        // }
        // scons << " - " << branchMin << " d" << dCounter << " >= 0\n";
        // for (int i : inputIdx)
        //     scons << "A" << i << " + ";
        // for (int i = 0; i < outputIdx.size(); ++i) {
        //     scons << "A" << outputIdx[i];
        //     if (i < outputIdx.size() - 1)
        //         scons << " + ";
        // }
        // scons << " <= " << branchMax << "\n";
        //
        // for (int i : inputIdx)
        //     scons << "d" << dCounter << " - A" << i << " >= 0\n";
        // dCounter++;
        //
        // int omega = outputIdx.size();
        // for (int i = 0; i < inputIdx.size(); ++i) {
        //     if (i != inputIdx.size() - 1)
        //         scons << omega << " A" << inputIdx[i] << " + ";
        //     else
        //         scons << omega << " A" << inputIdx[i];
        // }
        // for (auto i : outputIdx) {
        //     scons << " - A" << i;
        // }
        // scons << " >= 0\n";

        // 如果存在非空的不等式集合 ineqs，则添加不等式约束
        if (ineqs.size() > 1) {

            for (auto ineq : ineqs) {
                int idx = 0;

                // 遍历输入变量，根据不等式中的系数构造约束
                for (auto i : inputIdx) {
                    if ((ineq[idx]) >= 0)
                        scons << " + " << abs((ineq[idx])) << " A" << i; // 正系数
                    else
                        scons << " - " << abs((ineq[idx])) << " A" << i; // 负系数
                    idx++;
                }

                // 遍历输出变量，根据不等式中的系数构造约束
                for (auto i : outputIdx) {
                    if ((ineq[idx]) >= 0)
                        scons << " + " << abs((ineq[idx])) << " A" << i; // 正系数
                     else
                        scons << " - " << abs((ineq[idx])) << " A" << i; // 负系数
                    idx++;
                }

                for (int i=0;i<extLen;i++) {
                    if ((ineq[idx]) >= 0)
                        scons << " + " << abs((ineq[idx])) << " P" << i+Pcounter; // 正系数
                    else
                        scons << " - " << abs((ineq[idx])) << " P" << i+Pcounter; // 负系数
                    idx++;
                }

                // 添加不等式的右端常数项
                if ((ineq[idx]) > 0)
                    scons << " >= -" << abs((ineq[idx])) << "\n";
                else
                    scons << " >= " << abs((ineq[idx])) << "\n";
            }
            Pcounter+=extLen;
        }
    }
    scons.close();
}

//比特级异或的MILP限制条件 需要不同的三种
void TruncDiffBPTMILPcons::bXorC1(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &dCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bXORc1 ! " << std::endl;
    } else {
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " + x" << outputIdx << " - 2 d" << dCounter << " >= 0\n";
        scons << "d" << dCounter << " - x" << inputIdx1 << " >= 0\n";
        scons << "d" << dCounter << " - x" << inputIdx2 << " >= 0\n";
        scons << "d" << dCounter << " - x" << outputIdx << " >= 0\n";
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " + x" << outputIdx << " <= 2\n";
        dCounter++;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::bXorC2(std::string path, int inputIdx1, int inputIdx2, int outputIdx) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bXORc2 ! " << std::endl;
    } else {
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " + x" << outputIdx << " <= 2\n";
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " - x" << outputIdx << " >= 0\n";
        scons << "x" << inputIdx1 << " - x" << inputIdx2 << " + x" << outputIdx << " >= 0\n";
        scons << "-x" << inputIdx1 << " + x" << inputIdx2 << " + x" << outputIdx << " >= 0\n";
    }
    scons.close();
}

void TruncDiffBPTMILPcons::bXorC3(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &dCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bXORc3 ! " << std::endl;
    } else {
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " + x" << outputIdx << " - 2 d" << dCounter << " = 0\n";
        dCounter++;
    }
    scons.close();
}
//生成并写入与矩阵条目相关的约束条件到指定文件中
void TruncDiffBPTMILPcons::bMatrixEntryC12(std::string path, std::vector<std::vector<int>> inputIdx, std::vector<int> outputIdx,
                                   std::vector<int> overflows, std::vector<int> module, int &xCounter, int &yCounter,
                                   int &fCounter, int &dCounter, int chooser) {
//从 inputIdx 中提取两个输入向量 input1 和 input2，并初始化一个空的输出向量 output。
    std::vector<int> input1 = inputIdx[0];
    std::vector<int> input2 = inputIdx[1];
    std::vector<int> output;
    //遍历 input1 的每个元素，为每个元素生成一个新的输出变量，并将其添加到 output 向量中，同时更新 xCounter
    for (int i = 0; i < input1.size(); ++i) {
        output.push_back(xCounter);
        xCounter++;
    }
    //todo:这个选择器的值是根据什么决定的？
    for (int i = 0; i < input1.size(); ++i) {
        if (chooser == 1)
            bXorC1(path, input1[i], input2[i], output[i], dCounter);
        else if (chooser == 2)
            bXorC2(path, input1[i], input2[i], output[i]);
    }
    std::vector<int> lastOut;
    //如果 inputIdx 中有超过两个输入向量，函数会继续处理这些额外的输入向量。对于每个额外的输入向量，
    //函数会更新 input1 和 input2，并生成新的输出变量和相应的约束条件。
    if (inputIdx.size() > 2) {
        for (int i = 2; i < inputIdx.size(); ++i) {
            //将 inputIdx[i] 的内容转移到 input1，并使 inputIdx[i] 处于有效但未指定的状态。这在处理大型数据结构或在移动后不再需要原始对象时特别有用。
            //避免不必要的数据复制、优化性能非常有用。
            input1 = std::move(inputIdx[i]);
            input2 = std::move(output);
            output.clear();
            //重复计算
            for (int j = 0; j < input1.size(); ++j) {
                output.push_back(xCounter);
                xCounter++;
            }
            for (int j = 0; j < input1.size(); ++j) {
                if (chooser == 1)
                    bXorC1(path, input1[j], input2[j], output[j], dCounter);
                else if (chooser == 2)
                    bXorC2(path, input1[j], input2[j], output[j]);
            }
            if (i == inputIdx.size() - 1)
                lastOut = std::move(output);
        }
    }

    //判断是否存在溢出
    int fIdx = fCounter;
    fCounter++;
    bool fFlag = true;
    //以追加模式打开一个文件进行写操作
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        //不存在溢出情况
        //todo  怎么感觉是否overflow跟本次运算无关，是运算前就知道的啊，这个函数一点没提到
        if (overflows.size() == 0) {
            fFlag = false;
            for (int i = 0; i < lastOut.size(); ++i) {
                scons << "x" << outputIdx[i] << " - x" << lastOut[i] << " = 0\n";
            }
        }
        else if (overflows.size() == 1) {
            scons << "f" << fIdx << " - x" << overflows[0] << " = 0\n";
        } else if (overflows.size() >= 2) {
            int XORout = xCounter;
            xCounter++;
            if (chooser == 1)
                bXorC1(path, overflows[0], overflows[1], XORout, dCounter);
            else if (chooser == 2)
                bXorC2(path, overflows[0], overflows[1], XORout);
            if (overflows.size() > 2) {
                for (int i = 2; i < overflows.size(); ++i) {
                    int in1 = overflows[i], in2 = XORout;
                    XORout = xCounter;
                    xCounter++;
                    if (chooser == 1)
                        bXorC1(path, in1, in2, XORout, dCounter);
                    else if (chooser == 2)
                        bXorC2(path, in1, in2, XORout);
                }
            }
            scons << "f" << fIdx << " - x" << XORout << " = 0\n";
        }
    }
    if (fFlag) {
        //不同的模式约束不同
        for (int i = 0; i < module.size(); ++i) {
            //两个变量始终相等 的关系，与 f[fIdx] 的值无关。
            if (module[module.size()-1-i] == 0) {
                scons << "f" << fIdx << " == 1 -> " << "x" << outputIdx[module.size()-1-i] << " - x" << lastOut[i] << " = 0\n";
                scons << "f" << fIdx << " == 0 -> " << "x" << outputIdx[module.size()-1-i] << " - x" << lastOut[i] << " = 0\n";
            } else if (module[module.size()-1-i] == 1) {
                // 两个变量的关系取决于 f[fIdx] 的值：
                //当 f[fIdx] == 1 时，它们必须互为相反数。
                //当 f[fIdx] == 0 时，它们必须相等。
                scons << "f" << fIdx << " == 1 -> " << "x" << outputIdx[module.size() - 1 - i] << " + x" << lastOut[i] << " = 0\n";
                scons << "f" << fIdx << " == 0 -> " << "x" << outputIdx[module.size()-1-i] << " - x" << lastOut[i] << " = 0\n";
            }
        }
    }
}
//n bits异或一个数
//辅助变量 y[yCounter]
void TruncDiffBPTMILPcons::bNXorC3(std::string path, std::vector<int> inputIdx, int outputIdx, int &yCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bNXorC3 ! " << std::endl;
    } else {
        int x0Counter = 0;
        for (int i = 0; i < inputIdx.size() - 1; ++i) {
            scons << "x" << inputIdx[i] << " + ";
            //记录输入中为0的比特个数
            if (inputIdx[i] == 0)
                x0Counter++;
        }
        if (inputIdx[inputIdx.size() - 1] == 0)
            x0Counter++;
        scons << "x" << inputIdx[inputIdx.size() - 1] << " - 2 y" << yCounter << " - x" << outputIdx << " = 0\n";
        scons << "y" << yCounter << " >= 0\n";
        scons << "y" << yCounter << " - " << (inputIdx.size() - x0Counter)/2 << " <= 0\n";
        yCounter++;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::bMatrixEntryC3(std::string path, std::vector<std::vector<int>> inputIdx, std::vector<int> outputIdx,
                                  std::vector<int> overflows, std::vector<int> module, int &xCounter, int &yCounter,
                                  int &fCounter) {
    // 定义输出变量，用于存储异或结果
    std::vector<int> output;
    for (int i = 0; i < outputIdx.size(); ++i) {
        output.push_back(xCounter); // 为每个输出分配一个新的布尔变量索引
        xCounter++;
    }

    // 遍历输入矩阵的每一列，并为每列生成异或约束
    for (int i = 0; i < inputIdx[0].size(); ++i) {
        std::vector<int> tInput; // 当前列对应的输入布尔变量
        for (int j = 0; j < inputIdx.size(); ++j) {
            tInput.push_back(inputIdx[j][i]); // 提取每一行的布尔变量
        }
        bNXorC3(path, tInput, output[i], yCounter); // 为当前列生成异或约束
    }

    // 处理溢出和进位关系
    int fIdx = fCounter; // 当前进位/溢出标志变量的索引
    fCounter++;
    bool fFlag = true;   // 标记是否需要处理模运算约束
    std::ofstream scons(path, std::ios::app); // 打开文件以追加写入
    if (!scons) {
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        // 如果没有溢出变量
        if (overflows.empty()) {
            fFlag = false; // 无需处理模运算
            for (int i = 0; i < output.size(); ++i) {
                // 将输出变量与实际计算结果绑定
                scons << "x" << outputIdx[i] << " - x" << output[i] << " = 0\n";
            }
        }
        // 如果只有一个溢出变量
        else if (overflows.size() == 1) {
            // 溢出标志与溢出变量绑定
            scons << "f" << fIdx << " - x" << overflows[0] << " = 0\n";
        }
        // 如果有多个溢出变量
        else if (overflows.size() >= 2) {
            for (int i = 0; i < overflows.size() - 1; ++i) {
                // 将所有溢出变量的和写入约束
                scons << "x" << overflows[i] << " + ";
            }
            // 处理最后一个溢出变量，加上辅助变量和进位标志
            scons << "x" << overflows[overflows.size() - 1] << " - 2 y" << yCounter << " + f" << fIdx << " = 0\n";
            // 辅助变量的约束条件：非负性
            scons << "y" << yCounter << " >= 0\n";
            // 辅助变量的约束条件：上限限制
            scons << "y" << yCounter << " - " << (overflows.size() + 1) / 2 << " <= 0\n";
            yCounter++;
        }
    }

    // 如果需要处理模运算
    if (fFlag) {
        for (int i = 0; i < module.size(); ++i) {
            if (module[module.size() - 1 - i] == 0) {
                // 模运算条件为 0 的情况
                scons << "f" << fIdx << " == 1 -> " << "x" << outputIdx[module.size() - 1 - i] << " - x" << output[i] << " = 0\n";
                scons << "f" << fIdx << " == 0 -> " << "x" << outputIdx[module.size() - 1 - i] << " - x" << output[i] << " = 0\n";
            } else if (module[module.size() - 1 - i] == 1) {
                // 模运算条件为 1 的情况
                scons << "f" << fIdx << " == 1 -> " << "x" << outputIdx[module.size() - 1 - i] << " + x" << output[i] << " = 0\n";
                scons << "f" << fIdx << " == 0 -> " << "x" << outputIdx[module.size() - 1 - i] << " - x" << output[i] << " = 0\n";
            }
        }
    }

    scons.close(); // 关闭文件
}


void TruncDiffBPTMILPcons::bSboxC1(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int branchMin, int &dCounter, int &ACounter, bool ifInjective) {
    // 打开文件用于追加写入
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl; // 如果路径有误，打印错误信息
    } else {
        // 添加分支数约束
        // 第一个约束：输入变量与输出变量的加和减去分支最小值 * dCounter 的值必须大于等于 0
        for (auto i : inputIdx)
            scons << "x" << i << " + "; // 遍历输入变量并写入到约束中
        for (int i = 0; i < outputIdx.size(); ++i) {
            if (i != outputIdx.size() - 1)
                scons << "x" << outputIdx[i] << " + "; // 输出变量加和
            else
                scons << "x" << outputIdx[i];
        }
        scons << " - " << branchMin << " d" << dCounter << " >= 0\n";

        // 第二个约束：dCounter 的值必须大于等于所有输入变量和 与 输出变量和（其实是两个不等式）
        for (auto i : inputIdx)
            scons << "d" << dCounter << " - x" << i << " >= 0\n";
        for (auto i : outputIdx)
            scons << "d" << dCounter << " - x" << i << " >= 0\n";
        dCounter++; // 更新 dCounter

        // 添加另一种分支数相关的辅助变量约束
        //ACounter 确保非零出入差分使得S盒活跃
        // 第三个约束：输入变量加和减去辅助变量 ACounter 必须大于等于 0
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << "x" << inputIdx[i] << " + ";
            else
                scons << "x" << inputIdx[i];
        }
        scons << " - A" << ACounter << " >= 0\n";

        // 第四个约束：ACounter 必须大于等于每个输入变量
        for (auto i : inputIdx)
            scons << "A" << ACounter << " - x" << i << " >= 0\n";
        ACounter++; // 更新 ACounter

        // 如果 S-box 是单射 (injective)，需要添加特殊的单射约束
        //输入输出比特数不同的 S-box。
        if (ifInjective) {
            int omega = inputIdx.size(); // omega 值等于输入变量的数量

            // 第五个约束：omega * 输入变量加和减去输出变量加和必须大于等于 0
            for (int i = 0; i < inputIdx.size(); ++i) {
                if (i != inputIdx.size() - 1)
                    scons << omega << " x" << inputIdx[i] << " + ";
                else
                    scons << omega << " x" << inputIdx[i];
            }
            for (auto i : outputIdx) {
                scons << " - x" << i; // 减去输出变量
            }
            scons << " >= 0\n";

            // 第六个约束：omega * 输出变量加和减去输入变量加和必须大于等于 0
            for (int i = 0; i < outputIdx.size(); ++i) {
                if (i != outputIdx.size() - 1)
                    scons << omega << " x" << outputIdx[i] << " + ";
                else
                    scons << omega << " x" << outputIdx[i];
            }
            for (auto i : inputIdx) {
                scons << " - x" << i; // 减去输入变量
            }
            scons << " >= 0\n";
        }

        // 如果存在非空的不等式集合 ineqs，则添加不等式约束
        if (ineqs.size() > 1) {
            for (auto ineq : ineqs) {
                int idx = 0;

                // 遍历输入变量，根据不等式中的系数构造约束
                for (auto i : inputIdx) {
                    if ((ineq[idx]) >= 0)
                        scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                    else
                        scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                    idx++;
                }

                // 遍历输出变量，根据不等式中的系数构造约束
                for (auto i : outputIdx) {
                    if ((ineq[idx]) >= 0)
                        scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                    else
                        scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                    idx++;
                }

                // 添加不等式的右端常数项
                if ((ineq[idx]) > 0)
                    scons << " >= -" << abs((ineq[idx])) << "\n";
                else
                    scons << " >= " << abs((ineq[idx])) << "\n";
            }
        }
    }
    scons.close(); // 关闭文件
}

//不包含分支数 用于线性建模
void TruncDiffBPTMILPcons::bSboxC2(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int &ACounter, bool ifInjective) {
    // 打开文件用于追加写入
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl; // 如果文件路径错误，打印错误信息
    } else {
        // 添加辅助变量 A 的约束
        // 约束 1：输入变量加和 - A >= 0
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << "x" << inputIdx[i] << " + ";
            else
                scons << "x" << inputIdx[i]; // 最后一项不加 "+"
        }
        scons << " - A" << ACounter << " >= 0\n";

        // 约束 2：A - 每个输入变量 >= 0
        for (auto i : inputIdx)
            scons << "A" << ACounter << " - x" << i << " >= 0\n";
        ACounter++; // 更新辅助变量计数器

        // 如果需要验证单射性
        if (ifInjective) {
            int omega = inputIdx.size(); // omega 表示输入变量的数量

            // 约束 3：omega * 输入变量加和 - 输出变量加和 >= 0
            for (int i = 0; i < inputIdx.size(); ++i) {
                if (i != inputIdx.size() - 1)
                    scons << omega << " x" << inputIdx[i] << " + ";
                else
                    scons << omega << " x" << inputIdx[i];
            }
            for (auto i : outputIdx) {
                scons << " - x" << i; // 减去每个输出变量
            }
            scons << " >= 0\n";

            // 约束 4：omega * 输出变量加和 - 输入变量加和 >= 0
            for (int i = 0; i < outputIdx.size(); ++i) {
                if (i != outputIdx.size() - 1)
                    scons << omega << " x" << outputIdx[i] << " + ";
                else
                    scons << omega << " x" << outputIdx[i];
            }
            for (auto i : inputIdx) {
                scons << " - x" << i; // 减去每个输入变量
            }
            scons << " >= 0\n";
        }

        // 添加线性不等式约束
        for (auto ineq : ineqs) {
            int idx = 0;

            // 遍历输入变量，根据不等式的系数构造线性约束
            for (auto i : inputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                idx++;
            }

            // 遍历输出变量，根据不等式的系数构造线性约束
            for (auto i : outputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                idx++;
            }

            // 添加不等式右端的常数项
            if ((ineq[idx]) > 0)
                scons << " >= -" << abs((ineq[idx])) << "\n";
            else
                scons << " >= " << abs((ineq[idx])) << "\n";
        }
    }

    // 关闭文件
    scons.close();
}

//只有不等式 不考虑单射情况 满足基本建模要求
void TruncDiffBPTMILPcons::bSboxC3(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int &ACounter) {
    // 打开文件用于追加写入
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl; // 如果文件路径错误，打印错误信息
    } else {
        // 添加辅助变量 A 的约束
        // 约束 1：输入变量加和 - A >= 0
        for (int i = 0; i < inputIdx.size(); ++i) {
            if (i != inputIdx.size() - 1)
                scons << "x" << inputIdx[i] << " + ";
            else
                scons << "x" << inputIdx[i]; // 最后一项不加 "+"
        }
        scons << " - A" << ACounter << " >= 0\n";

        // 约束 2：A - 每个输入变量 >= 0
        for (auto i : inputIdx)
            scons << "A" << ACounter << " - x" << i << " >= 0\n";
        ACounter++; // 更新辅助变量计数器

        // 添加线性不等式约束
        for (auto ineq : ineqs) {
            int idx = 0;

            // 遍历输入变量，根据不等式的系数构造线性约束
            for (auto i : inputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                idx++;
            }

            // 遍历输出变量，根据不等式的系数构造线性约束
            for (auto i : outputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i; // 正系数
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i; // 负系数
                idx++;
            }

            // 添加不等式右端的常数项
            if ((ineq[idx]) > 0)
                scons << " >= -" << abs((ineq[idx])) << "\n";
            else
                scons << " >= " << abs((ineq[idx])) << "\n";
        }
    }

    // 关闭文件
    scons.close();
}


void TruncDiffBPTMILPcons::bAddC(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx,
                         std::vector<std::vector<int>> ineqs, int &dCounter, int &PCounter) {
    // 输入向量 inputIdx1 和 inputIdx2 是加法的两个输入，outputIdx 是加法的输出
    // addSize 表示输入向量的大小（输入和输出向量大小相等）
    int addSize = inputIdx1.size();

    // 打开文件用于追加约束
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl; // 文件路径错误时，打印错误信息
    } else {
        // 为加法器的最高位生成约束
        // 约束 1：x[input1] + x[input2] + x[output] <= 2
        scons << "x" << inputIdx1[addSize - 1] << " + x" << inputIdx2[addSize - 1]
              << " + x" << outputIdx[addSize - 1] << " <= 2\n";

        // 约束 2：x[input1] + x[input2] + x[output] - 2d[dCounter] >= 0
        scons << "x" << inputIdx1[addSize - 1] << " + x" << inputIdx2[addSize - 1]
              << " + x" << outputIdx[addSize - 1] << " - 2 d" << dCounter << " >= 0\n";

        // 约束 3：d[dCounter] - x[input1] >= 0
        scons << "d" << dCounter << " - x" << inputIdx1[addSize - 1] << " >= 0\n";
        // 约束 4：d[dCounter] - x[input2] >= 0
        scons << "d" << dCounter << " - x" << inputIdx2[addSize - 1] << " >= 0\n";
        // 约束 5：d[dCounter] - x[output] >= 0
        scons << "d" << dCounter << " - x" << outputIdx[addSize - 1] << " >= 0\n";

        // 更新 dCounter（溢出辅助变量计数器）
        dCounter++;

        // 从最高位开始为每一位生成不等式约束
        for (int i = addSize - 1; i > 0; --i) {
            for (auto ineq : ineqs) {
                int idx = 0;

                // 为 inputIdx1[i] 添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx1[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx1[i];
                idx++;

                // 为 inputIdx2[i] 添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx2[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx2[i];
                idx++;

                // 为 outputIdx[i] 添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << outputIdx[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << outputIdx[i];
                idx++;

                // 为 inputIdx1[i-1]（下一位）添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx1[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx1[i - 1];
                idx++;

                // 为 inputIdx2[i-1]（下一位）添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx2[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx2[i - 1];
                idx++;

                // 为 outputIdx[i-1]（下一位）添加系数和约束
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << outputIdx[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << outputIdx[i - 1];
                idx++;

                // 添加不等式的常数部分
                if (ineq[idx] > 0)
                    scons << " >= -" << abs(ineq[idx]) << "\n";
                else
                    scons << " >= +" << abs(ineq[idx]) << "\n";
            }
        }
    }

    // 关闭文件
    scons.close();
}


void TruncDiffBPTMILPcons::bAndOrC(std::string path, int inputIdx1, int inputIdx2, int outputIdx) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bAndC1 ! " << std::endl;
    } else {
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " - x" << outputIdx << " >= 0\n";
    }
    scons.close();
}

void TruncDiffBPTMILPcons::dSboxC1(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int branchMin, int &dCounter, int &PCounter,
                           bool ifInjective, int extLen) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        for (auto i : inputIdx)
            scons << "x" << i << " + ";
        for (int i = 0; i < outputIdx.size(); ++i) {
            if (i != outputIdx.size() - 1)
                scons << "x" << outputIdx[i] << " + ";
            else
                scons << "x" << outputIdx[i];
        }
        scons << " - " << branchMin << " d" << dCounter << " >= 0\n";
        for (auto i : inputIdx)
            scons << "d" << dCounter << " - x" << i << " >= 0\n";
        for (auto i : outputIdx)
            scons << "d" << dCounter << " - x" << i << " >= 0\n";
        dCounter++;

        if (ifInjective) {
            int omega = inputIdx.size();
            for (int i = 0; i < inputIdx.size(); ++i) {
                if (i != inputIdx.size() - 1)
                    scons << omega << " x" << inputIdx[i] << " + ";
                else
                    scons << omega << " x" << inputIdx[i];
            }
            for (auto i : outputIdx) {
                scons << " - x" << i;
            }
            scons << " >= 0\n";
            for (int i = 0; i < outputIdx.size(); ++i) {
                if (i != outputIdx.size() - 1)
                    scons << omega << " x" << outputIdx[i] << " + ";
                else
                    scons << omega << " x" << outputIdx[i];
            }
            for (auto i : inputIdx) {
                scons << " - x" << i;
            }
            scons << " >= 0\n";
        }

        for (auto ineq : ineqs) {
            int idx = 0;
            for (auto i : inputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (auto i : outputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (int i = 0; i < extLen; ++i) {
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " P" << i + PCounter;
                else
                    scons << " - " << abs(ineq[idx]) << " P" << i + PCounter;
                idx++;
            }
            if ((ineq[idx]) > 0)
                scons << " >= -" << abs((ineq[idx])) << "\n";
            else
                scons << " >= " << abs((ineq[idx])) << "\n";
        }
        PCounter += extLen;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::dSboxC2(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int &PCounter, bool ifInjective, int extLen) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        if (ifInjective) {
            int omega = inputIdx.size();
            for (int i = 0; i < inputIdx.size(); ++i) {
                if (i != inputIdx.size() - 1)
                    scons << omega << " x" << inputIdx[i] << " + ";
                else
                    scons << omega << " x" << inputIdx[i];
            }
            for (auto i : outputIdx) {
                scons << " - x" << i;
            }
            scons << " >= 0\n";
            for (int i = 0; i < outputIdx.size(); ++i) {
                if (i != outputIdx.size() - 1)
                    scons << omega << " x" << outputIdx[i] << " + ";
                else
                    scons << omega << " x" << outputIdx[i];
            }
            for (auto i : inputIdx) {
                scons << " - x" << i;
            }
            scons << " >= 0\n";
        }

        for (auto ineq : ineqs) {
            int idx = 0;
            for (auto i : inputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (auto i : outputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (int i = 0; i < extLen; ++i) {
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " P" << i + PCounter;
                else
                    scons << " - " << abs(ineq[idx]) << " P" << i + PCounter;
                idx++;
            }
            if ((ineq[idx]) > 0)
                scons << " >= -" << abs((ineq[idx])) << "\n";
            else
                scons << " >= " << abs((ineq[idx])) << "\n";
        }
        PCounter += extLen;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::dSboxC3(std::string path, std::vector<int> inputIdx, std::vector<int> outputIdx,
                           std::vector<std::vector<int>> ineqs, int &PCounter, int extLen) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        for (auto ineq : ineqs) {
            int idx = 0;
            for (auto i : inputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (auto i : outputIdx) {
                if ((ineq[idx]) >= 0)
                    scons << " + " << abs((ineq[idx])) << " x" << i;
                else
                    scons << " - " << abs((ineq[idx])) << " x" << i;
                idx++;
            }
            for (int i = 0; i < extLen; ++i) {
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " P" << i + PCounter;
                else
                    scons << " - " << abs(ineq[idx]) << " P" << i + PCounter;
                idx++;
            }
            if ((ineq[idx]) > 0)
                scons << " >= -" << abs((ineq[idx])) << "\n";
            else
                scons << " >= " << abs((ineq[idx])) << "\n";
        }
        PCounter += extLen;
    }
    scons.close();
}

void TruncDiffBPTMILPcons::dAddC(std::string path, std::vector<int> inputIdx1, std::vector<int> inputIdx2, std::vector<int> outputIdx,
                         std::vector<std::vector<int>> ineqs, int &dCounter, int &PCounter) {
    int addSize = inputIdx1.size();
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path ! " << std::endl;
    } else {
        scons << "x" << inputIdx1[addSize - 1] << " + x" << inputIdx2[addSize - 1] << " + x" << outputIdx[addSize - 1] << " <= 2\n";
        scons << "x" << inputIdx1[addSize - 1] << " + x" << inputIdx2[addSize - 1] << " + x" << outputIdx[addSize - 1] << " - 2 d" << dCounter << " >= 0\n";
        scons << "d" << dCounter << " - x" << inputIdx1[addSize - 1] << " >= 0\n";
        scons << "d" << dCounter << " - x" << inputIdx2[addSize - 1] << " >= 0\n";
        scons << "d" << dCounter << " - x" << outputIdx[addSize - 1] << " >= 0\n";
        dCounter++;

        for (int i = addSize - 1; i > 0; --i) {
            for (auto ineq : ineqs) {
                int idx = 0;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx1[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx1[i];
                idx++;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx2[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx2[i];
                idx++;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << outputIdx[i];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << outputIdx[i];
                idx++;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx1[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx1[i - 1];
                idx++;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << inputIdx2[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << inputIdx2[i - 1];
                idx++;
                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " x" << outputIdx[i - 1];
                else
                    scons << " - " << abs(ineq[idx]) << " x" << outputIdx[i - 1];
                idx++;

                if (ineq[idx] >= 0)
                    scons << " + " << abs(ineq[idx]) << " P" << PCounter;
                else
                    scons << " - " << abs(ineq[idx]) << " P" << PCounter;
                idx++;

                if (ineq[idx] > 0)
                    scons << " >= -" << abs(ineq[idx]) << "\n";
                else
                    scons << " >= +" << abs(ineq[idx]) << "\n";
            }
            PCounter++;
        }
    }
    scons.close();
}

void TruncDiffBPTMILPcons::dAndOrC(std::string path, int inputIdx1, int inputIdx2, int outputIdx, int &PCounter) {
    std::ofstream scons(path, std::ios::app);
    if (!scons){
        std::cout << "Wrong file path of bAndC1 ! " << std::endl;
    } else {
        scons << "- x" << inputIdx1 << " - x" << inputIdx2 << " - x" << outputIdx << " + 3 P" << PCounter << " >= 0\n";
        scons << "x" << inputIdx1 << " + x" << inputIdx2 << " - P" << PCounter << " >= 0\n";
        PCounter++;
    }
    scons.close();
}




