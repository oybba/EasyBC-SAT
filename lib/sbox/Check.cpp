//
// Created by Septi on 9/7/2022.
//
#include "Check.h"

std::vector<int> Check::ref_poss_init(SboxM sboxM) {
    std::vector<int> ref_ans;
    std::vector<std::string> ref_initial = sboxM.get_poss();
    for (const auto& i : ref_initial)
        ref_ans.push_back(utilities::b_to_d(std::stol(i)));
    std::cout << "totally " << ref_ans.size() << " possible points" << std::endl;
    return ref_ans;
}
//将二进制的不可能点转化为十进制（为啥要转换？）
std::vector<int> Check::ref_imposs_init(SboxM sboxM) {
    std::vector<int> ref_ans;
    std::vector<std::string> ref_initial = sboxM.get_imposs();
    for (const auto& i : ref_initial)
        ref_ans.push_back(utilities::b_to_d(std::stol(i)));
    std::cout << "totally " << ref_ans.size() << " impossible points" << std::endl;
    return ref_ans;
}
//将输入的二维整数向量 ineq_int 转换为 Ineq 对象的向量。
std::vector<Check::Ineq> Check::ineq_obt(std::vector<std::vector<int>> ineq_int) {
    std::vector<Ineq> ineq;
    if (ineq_int.empty()) {
        std::cout << "There is no inequality to be checked !" << std::endl;
        assert(false);
    }
    for (auto& item : ineq_int) {
        if (item.empty()) continue;
        int b = item[item.size() - 1];
        item.pop_back();
        ineq.push_back(Ineq(item, b));
    }
    //输出不等式数量
    std::cout << "INEQUALITY NUM " << ineq.size() << " \n" << std::endl;
    return ineq;
}

// 用于验证S盒模型是否满足给定的不等式集合，并输出检查结果。
void Check::check(SboxM sboxM, std::vector<std::vector<int>> ineq_int) {
    std::cout << "\n*********************** CHECKING START ***********************" << std::endl;
    //禁用了 C++ 标准库的 C 风格 I/O（如 printf 和 scanf）与 C++ 风格 I/O（如 std::cout 和 std::cin）之间的同步。
    //这可以提高 I/O 操作的性能，因为它避免了不必要的同步开销。
    std::ios_base::sync_with_stdio(false);
    // 获取当前的时间点，并将其存储在变量 start 中
    auto start = std::chrono::steady_clock::now();
    // 获取参考点和不等式集合
    std::vector<int> ref_ans = ref_poss_init(sboxM);
    std::vector<Ineq> ineq = ineq_obt(ineq_int);
    //dim不等式的维度，sol解的数量，tmp临时解的数量，
    //bsol解的标志，bref参考点的标志
    int dim = ineq[0].get_dim();
    int *sol = new int[1 << dim];
    int *tmp = new int[1 << dim];
    bool *bsol = new bool[1 << dim];
    bool *bref = new bool[1 << dim];

    //设置参考点
    for (int i = 0; i < (1 << dim); i++) bref[i] = false;
    for (int i = 0; i < ref_ans.size(); i++) bref[ref_ans[i]] = true;

    //标记所有解都有效
    for (int i = 0; i < (1 << dim); i++) sol[i] = i, bsol[i] = true;
    int sol_sz = (1 << dim);
    int tmp_sz = 0;
    //多线程锁
    omp_lock_t *lock = new omp_lock_t[1 << dim];
    for (int i = 0; i < (1 << dim); i++)
        omp_init_lock(&lock[i]);
    //设置线程数 16
    omp_set_num_threads(CK_THD);
    //每 512 个不等式输出一次检查进度。
    for (int i = 0; i < ineq.size(); i++) {
        if (i % 512 == 0)
            std::cout << "CHECKING inequality " << i << std::endl;
        Ineq &t = ineq[i];
// 使用 OpenMP 并行检查每个解是否满足不等式条件。
#pragma omp parallel for shared(t, sol, bsol)
        for (int j = 0; j < sol_sz; j++) {
            // sol[j] does not satisfy ineq[i]
            if (bsol[sol[j]] && !t(sol[j])) {
                omp_set_lock(&lock[j]);
                bsol[sol[j]] = false;//更新解的标志
                // this point is in ref
                if (bref[sol[j]]) {
                    std::cout << "WRONG: " << sol[j] << " " << utilities::d_to_b(sol[j]) << " is in refence set\n";
                    std::cout << "but not in ";
                    for (int k = 0; k < ineq[i].get_ineq().size(); ++k) {
                        std::cout << ineq[i].get_ineq()[k] << " ";
                    }
                    std::cout << std::endl;
                    exit(-1);
                }
                omp_unset_lock(&lock[j]);
            }
        }
//更新满足不等式的解
        tmp_sz = 0;
        for (int j = 0; j < sol_sz; j++)  // the left points
            if (bsol[sol[j]]) tmp[tmp_sz++] = sol[j];
        std::swap(sol, tmp);
        sol_sz = tmp_sz;
    }

    for (int i = 0; i < sol_sz; i++)
        bsol[sol[i]] = true;
//redund存储在解集中但不在参考点集中的点。miss存储在参考点集中但不在解集中的点。
    std::vector<int> redund;
    std::vector<int> miss;
    for (int i = 0; i < (1 << dim); i++) {
        if (bref[i] == bsol[i])
            continue;
        else if (bref[i] && !bsol[i])
            miss.push_back(i);
        else if (!bref[i] && bsol[i])
            redund.push_back(i);
    }
    std::cout << "done\n\n";
    //如果 redund 和 miss 向量都为空，表示解集与参考点集完全一致，输出 "CORRECT"。否则，输出"WRONG"，并分别输出冗余点和缺失点。
    if (redund.size() == 0 && miss.size() == 0)
        std::cout << "CORRECT\n"
                  << "solution set has indentical " << sol_sz << " points" << std::endl;
    else {
        std::cout << "WRONG\n" << std::endl;
        std::cout << "solution set has " << sol_sz << " points\n\n";
        if (redund.size()) {
            std::cout << "wrong points in sution set:\n";
            for (int i = 0; i < redund.size(); i++) std::cout << redund[i] << " ";
            std::cout << std::endl;
        }
        if (miss.size()) {
            std::cout << "missing points:\n";
            for (int i = 0; i < miss.size(); i++) std::cout << miss[i] << " ";
            std::cout << std::endl;
        }
    }
//销毁所有 OpenMP 锁 并释放内存。
    for (int i = 0; i < (1 << dim); i++) omp_destroy_lock(&lock[i]);
    delete[] sol;
    delete[] tmp;
    delete[] bsol;
    delete[] bref;
    delete[] lock;
//输出计时
    auto end = std::chrono::steady_clock::now();
    std::chrono::duration<double> elapsed_seconds = end - start;
    std::cout << "Elapsed time: " << elapsed_seconds.count() << "s\n";
    std::cout << "*********************** CHECKING OVER! ***********************\n" << std::endl;
}

