@cipher LED64

sbox uint4[16] s = {12, 5, 6, 11, 9, 0, 10, 13, 3, 14, 15, 8, 4, 7, 1, 2};

pbox uint[16] p = {0,1,2,3,5,6,7,4,10,11,8,9,15,12,13,14};

pboxm uint4[4][4] M = {{4,2,1,1},{8,6,5,6},{11,14,10,9},{2,2,15,11}};
#X^4+X+1
ffm uint4[16][16] M = {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15},
                        {0, 2, 4, 6, 8, 10, 12, 14, 3, 1, 7, 5, 11, 9, 15, 13},
                        {0, 3, 6, 5, 12, 15, 10, 9, 11, 8, 13, 14, 7, 4, 1, 2},
                        {0, 4, 8, 12, 3, 7, 11, 15, 6, 2, 14, 10, 5, 1, 13, 9},
                        {0, 5, 10, 15, 7, 2, 13, 8, 14, 11, 4, 1, 9, 12, 3, 6},
                        {0, 6, 12, 10, 11, 13, 7, 1, 5, 3, 9, 15, 14, 8, 2, 4},
                        {0, 7, 14, 9, 15, 8, 1, 6, 13, 10, 3, 4, 2, 5, 12, 11},
                        {0, 8, 3, 11, 6, 14, 5, 13, 12, 4, 15, 7, 10, 2, 9, 1},
                        {0, 9, 1, 8, 2, 11, 3, 10, 4, 13, 5, 12, 6, 15, 7, 14},
                        {0, 10, 7, 13, 14, 4, 9, 3, 15, 5, 8, 2, 1, 11, 6, 12},
                        {0, 11, 5, 14, 10, 1, 15, 4, 7, 12, 2, 9, 13, 6, 8, 3},
                        {0, 12, 11, 7, 5, 9, 14, 2, 10, 6, 1, 13, 15, 3, 4, 8},
                        {0, 13, 9, 4, 1, 12, 8, 5, 2, 15, 11, 6, 3, 14, 10, 7},
                        {0, 14, 15, 1, 13, 3, 2, 12, 9, 7, 6, 8, 4, 10, 11, 5},
                        {0, 15, 13, 2, 9, 6, 4, 11, 1, 14, 12, 3, 8, 7, 5, 10}};

#每一轮必须要有key，虽然没用到
r_fn uint4[16] round_function(uint8 r,uint4[4] key, uint4[16] input) {
#先忽略轮常量
    uint4[16] s_out;

    #16个sbox的话，直接循环就好了
    for (i from 0 to 15) {
        s_out[i] = s<input[i]>;
    }


    #p置换 但是要把pbox换成word的
    uint4[16] p_out = p<s_out>;

    uint4[16] m_out;
    for (i from 0 to 3) {
        # 实际上进行矩阵乘法是每一列，所以取每一列的元素不能用View连续取四位，而是一位一位取。
        uint4[4] mtemp = {p_out[i], p_out[i + 4], p_out[i + 8], p_out[i + 12]};
        uint4[4] sm_out = M * mtemp;

        m_out[i] = sm_out[0];
        m_out[i + 4] = sm_out[1];
        m_out[i + 8] = sm_out[2];
        m_out[i + 12] = sm_out[3];
    }

    return m_out;
}



#明文改成是4*4的16个cell
#一个step是4轮 明文64
fn uint4[16] enc(uint4[144] key, uint4[16] r_plaintext){
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i];
    }
    #1
    for (i from 1 to 4) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+16];
    }
    #2
    for (i from 5 to 8) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+32];
    }

    #3
    for (i from 9 to 12) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+48];
    }

    #4
    for (i from 13 to 16) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+64];
    }

    #5
    for (i from 17 to 20) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+80];
    }

    #6
    for (i from 21 to 24) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+96];
    }

    #7
    for (i from 25 to 28) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+112];
    }

    #8
    for (i from 29 to 32) {
        r_plaintext = round_function(i  , View(key, (i - 1) * 4, i * 4 - 1),r_plaintext);
    }
    for(i from 0 to 15){
        r_plaintext[i] = r_plaintext[i] ^ key[i+128];
    }
    return r_plaintext;
}
