//
// Created by Septi on 8/29/2022.
//
#include "SboxModel.h"
#include <set>
#include <numeric>
#include <limits>
#include <stdexcept>

SboxM::SboxM(std::string name, std::vector<int> sbox, std::string mode) :
    name_(std::move(name)), sbox_(std::move(sbox)), mode_(std::move(mode)) {

    this->ddtInputSize_ = this->sbox_.size();
    auto tmp = std::max_element(this->sbox_.begin(), this->sbox_.end());
    this->ddtOutputSize_ = this->sbox_[tmp - this->sbox_.begin()] + 1;
    this->sboxInputSize_ = int(log2(this->ddtInputSize_));
    this->sboxOutputSize_ = int(log2(this->ddtOutputSize_));

    if (mode_ == "AS")
        ddtPath_ = path_ + "AS/";
    else if (mode_ == "DC")
        ddtPath_ = path_ + "DC/";
    path_ = ddtPath_;
    ddtPath_ += "ddt/";
    ddt_gen();

    get_ext();
    pattern_ext();
    //sage_ext();
    trueTableGen();
    possBintoHex();
    sbox_cnf_red();
    //sbox_cnf_red_2();
}


SboxM::SboxM(std::string name, std::vector<int> sbox, std::string mode, std::string method) :
    SboxM(std::move(name), std::move(sbox), std::move(mode), std::move(method), -1) {}

SboxM::SboxM(std::string name, std::vector<int> sbox, std::string mode, std::string method, int splitPrecision) :
    name_(std::move(name)), sbox_(std::move(sbox)), mode_(std::move(mode)) ,method_(std::move(method)),
    splitPrecision_(splitPrecision) {

    this->ddtInputSize_ = this->sbox_.size();
    auto tmp = std::max_element(this->sbox_.begin(), this->sbox_.end());
    this->ddtOutputSize_ = this->sbox_[tmp - this->sbox_.begin()] + 1;
    this->sboxInputSize_ = int(log2(this->ddtInputSize_));
    this->sboxOutputSize_ = int(log2(this->ddtOutputSize_));

    if (mode_ == "AS")
        ddtPath_ = path_ + "AS/";
    else if (mode_ == "DC")
        ddtPath_ = path_ + "DC/";
    path_ = ddtPath_;
    ddtPath_ += "ddt/";
    ddt_gen();

    get_ext();
    pattern_ext();
    if (method_ == "milp")
        sage_ext();

    trueTableGen();
    possBintoHex();

    if (method_ == "sat") {
        sbox_cnf_red();
        //sbox_cnf_red_2();
    }



}

SboxM::SboxM(std::string name, std::string mode) : name_(std::move(name)), mode_(std::move(mode)) {
    path_ += "/ARX/";
    arxDiff();
}

void SboxM::ddt_gen() {
    int ddt[this->ddtInputSize_][this->ddtOutputSize_];
    for (int i = 0; i < this->ddtInputSize_; ++i)
        for (int j = 0; j < this->ddtOutputSize_; ++j)
            ddt[i][j] = 0;

    for (int i = 0; i < ddtInputSize_; ++i)
        for (int j = 0; j < this->ddtInputSize_; ++j) {
            int output1 = sbox_[i];
            int output2 = sbox_[j];
            if (this->ddtInputSize_ != this->ddtOutputSize_) {
                int outputIndex1 = ((i / 32) * 2 + (i % 2)) * 16 +
                                   ((i % 32) / 2);
                int outputIndex2 = ((j / 32) * 2 + (j % 2)) * 16 +
                                   ((j % 32) / 2);

                output1 = sbox_[outputIndex1];
                output2 = sbox_[outputIndex2];
            }
            ddt[i ^ j][output1 ^ output2]++;
        }

    ddtPath_ += std::to_string(int(log2(ddtInputSize_))) + "bits/";
    system(("mkdir -p " + ddtPath_).c_str());
    ddtPath_ += name_ + ".txt";
    system(("touch " + ddtPath_).c_str());
    std::ofstream fs;
    fs.open(ddtPath_);
    for (int i = 0; i < ddtInputSize_; ++i) {
        fs << '[';
        for (int j = 0; j < ddtOutputSize_; ++j)
            fs << ddt[i][j] << "  ";
        fs << ']' << '\n';
    }
    fs.close();
}

void SboxM::lat_gen() {
    int lat_len = sbox_.size();
    int lat[lat_len][lat_len];
    for (int i = 0; i < lat_len; ++i) {
        for (int j = 0; j < lat_len; ++j) {
            int total = 0;
            for (int k = 0; k < lat_len; ++k) {
                int inputMasked = k & i;
                int outputMasked = sbox_[k] & j;
                if ((binCounter1(inputMasked) - binCounter1(outputMasked)) % 2 == 0)
                    total = total + 1;
            }
            lat[i][j] = total - ceil(lat_len / 2);
        }
    }

    latPath_ += std::to_string(int(log2(lat_len))) + "bits/";
    system(("mkdir -p " + latPath_).c_str());
    latPath_ += name_ + ".txt";
    system(("touch " + latPath_).c_str());
    std::ofstream fs;
    fs.open(latPath_);
    for (int i = 0; i < lat_len; ++i) {
        fs << '[';
        for (int j = 0; j < lat_len; ++j)
            fs << lat[i][j] << "  ";
        fs << ']' << '\n';
    }
    fs.close();
}

int SboxM::binCounter1(int input) {
    std::string r;
    while (input != 0){
        r += ( input % 2 == 0 ? "0" : "1" );
        input /= 2;
    }
    int rtn = 0;
    for (auto c : r) {
        if (c == '1')
            rtn++;
    }
    return rtn;
}

void SboxM::get_ext() {
    int len = log2(sbox_.size());
    std::unordered_map<std::string, int> poss_t;
    std::string file_path;
    file_path = ddtPath_;

    std::ifstream file_extract;
    file_extract.open(file_path);
    std::vector<std::string> imposs_p;
    std::vector<std::string> poss_p;
    int count = 0;
    std::string temp;

    while (getline(file_extract, temp)) {
        std::vector<std::string> line = utilities::split(temp, " []");
        for (auto & i : line) {
            if (std::find(ddtProb_.begin(), ddtProb_.end(), std::stoi(i)) == ddtProb_.end()) {
                ddtProb_.push_back(std::stoi(i));
            }
        }
    }
    ddtProbNum_ = ddtProb_.size();
}

void SboxM::pattern_ext() {
    int len = log2(sbox_.size());
    std::unordered_map<std::string, int> possT;
    std::unordered_map<std::string, int> possT_cnf;
    std::string file_path;
    file_path = ddtPath_;

    std::vector<std::string> impossP;
    std::vector<std::string> possP;

    //sat方式的差分集合
    std::vector<std::string> possP_cnf;
    std::vector<std::string> impossP_cnf;

    int count = 0;
    std::string temp;

    bool usePreSet = false;
    int st = 0;
    if (len == 4) {
        if (ddtProbNum_ == 4) {
            for (auto p: {0, 2, 4, 16}) {
                for (auto ddtP: ddtProb_) {
                    if (p == ddtP) st++;
                }
            }
            extWeighted_ = {1, 2};
            weightnum_cnf = 3;
        } else if (ddtProbNum_ == 5) {
            for (auto p: {0, 2, 4, 6, 16}) {
                for (auto ddtP: ddtProb_) {
                    if (p == ddtP) st++;
                }
            }
            extWeighted_ = {600, 400, 283};
        }
    }
    else if (len == 5) {
        if (ddtProbNum_ == 5) {
            for (auto p: {0, 2, 4, 8, 32}) {
                for (auto ddtP: ddtProb_) {
                    if (p == ddtP) st++;
                }
            }
            extWeighted_ = {1, 3};
            weightnum_cnf = 4;
        }
    }
    else if (len == 6) {
        if (ddtProbNum_ == 10) {
            for (auto p: {64, 0, 6, 2, 4, 10, 12, 8, 14, 16}) {
                for (auto ddtP: ddtProb_) {
                    if (p == ddtP) st++;
                }
            }
            extWeighted_ = {1, 3};
        }
    }
    if (st == ddtProbNum_)
        usePreSet = true;
    else if (splitPrecision_ >= 0) {
        // split-count only needs the CNF encoding below; skip the MILP extended-weight search.
        extWeighted_.clear();
    }
    else {
        if (len <= 4) {
            SboxExC sboxExC(name_, int(pow(2, int(sqrt(sbox_.size()))) / 2), ddtProb_);
            extWeighted_ = sboxExC.getWeighted();
            std::vector<std::string> encodes = sboxExC.getEncodes();
            for (int i = 0; i < encodes.size(); ++i) {
                ddtProbEncode_[std::to_string(ddtProb_[i])] = encodes[i];
            }
        }
    }

    if (splitPrecision_ >= 0 && mode_ == "DC")
        split_count_encoding();

    std::ifstream file_extract;
    file_extract.open(file_path);
    while (getline(file_extract, temp)) {
        std::vector<std::string> line = utilities::split(temp, " []");
        std::bitset<SBOX_LENGTH> xIdx = count;
        for (int i = 0; i < line.size(); ++i) {
            std::bitset<SBOX_LENGTH> yIdx = i;
            if (line[i] != "0"){
                std::string poss = xIdx.to_string().substr(SBOX_LENGTH - this->sboxInputSize_, this->sboxInputSize_) +
                                   yIdx.to_string().substr(SBOX_LENGTH - this->sboxOutputSize_, this->sboxOutputSize_);

                possT[poss] = 1;
                std::string poss_cnf = poss;
                if (mode_ == "AS") {
                    possP.push_back(poss);
                    /*if (isAllZeros(poss)) {
                        poss_cnf += "0";
                    }else {
                        poss_cnf += "1";
                    }
                    possT_cnf[poss_cnf] = 1;
                    possP_cnf.push_back(poss_cnf);*/
                }
                else if (mode_ == "DC") {
                    if (usePreSet) {
                        if (ddtProbNum_ == 4) {
                            if (line[i] == "16") {
                                poss += "00";
                                poss_cnf += "000";
                            }
                            else if (line[i] == "4") {
                                poss += "01";
                                poss_cnf += "011";
                            }
                            else if (line[i] == "2") {
                                poss += "11";
                                poss_cnf += "111";
                            }

                        } else if (ddtProbNum_ == 5 and len == 4) {
                            if (line[i] == "16")
                                poss += "000";
                            else if (line[i] == "6")
                                poss += "001";
                            else if (line[i] == "4")
                                poss += "010";
                            else if (line[i] == "2")
                                poss += "100";
                        }
                        else if (ddtProbNum_ == 5 and len == 5) {
                            if (line[i] == "32") {
                                poss += "00";
                                poss_cnf += "0000";
                            }
                            else if (line[i] == "4") {
                                poss += "01";
                                poss_cnf += "0111";
                            }
                            else  if ( line[i] == "8") {
                                poss += "01";
                                poss_cnf += "0011";
                            }
                            else if (line[i] == "2") {
                                poss += "11";
                                poss_cnf += "1111";
                            }
                        }
                        else if (ddtProbNum_ == 10) {
                            if (line[i] == "64")
                                poss += "00";
                            else if (line[i] == "16" or line[i] == "14" or line[i] == "12")
                                poss += "10";
                            else if (line[i] == "10" or line[i] == "8" or line[i] == "6")
                                poss += "01";
                            else if (line[i] == "4" or line[i] == "2")
                                poss += "11";
                        }
                    } else {
                        poss += ddtProbEncode_[line[i]];
                    }
                    if (splitPrecision_ >= 0) {
                        // split-count: input/output difference + unary integer bits + fractional flags
                        poss_cnf = poss.substr(0, this->sboxInputSize_ + this->sboxOutputSize_) +
                                   splitCode_.at(std::stoi(line[i]));
                    }
                    possT[poss] = 1;
                    possT_cnf[poss_cnf] = 1;

                    possP.push_back(poss);

                    possP_cnf.push_back(poss_cnf);
                } else
                    assert(false);
            }
        }
        count++;
    }

    if (mode_ == "AS") {
        for (int i = 0; i < (1 << (this->sboxInputSize_ + this->sboxOutputSize_)); i++) {
            std::bitset<SBOX_LENGTH * 2> enumer = i;
            std::string imposs = enumer.to_string().substr(SBOX_LENGTH * 2 - (this->sboxInputSize_ + this->sboxOutputSize_),
                                                           (this->sboxInputSize_ + this->sboxOutputSize_));
            if (possT[imposs] == 1)
                continue;
            else
                impossP.push_back(imposs);
        }
        //sat AS
        /*for (int i = 0; i < (1 << ((this->sboxInputSize_ + this->sboxOutputSize_) + 1)); i++){
            std::bitset<SBOX_LENGTH * 2> enumer = i;
            std::string imposs_cnf = enumer.to_string().substr(SBOX_LENGTH * 2 - (this->sboxInputSize_ + this->sboxOutputSize_) - 1,
                                                           (this->sboxInputSize_ + this->sboxOutputSize_) + 1);
            if (possT_cnf[imposs_cnf] == 1)
                continue;
            else
                impossP_cnf.push_back(imposs_cnf);

        }*/
    } else {
        for (int i = 0; i < (1 << ((this->sboxInputSize_ + this->sboxOutputSize_) + extWeighted_.size())); i++){
            std::bitset<SBOX_LENGTH * 2> enumer = i;
            std::string imposs = enumer.to_string().substr(SBOX_LENGTH * 2 - (this->sboxInputSize_ + this->sboxOutputSize_) - extWeighted_.size(),
                                                           (this->sboxInputSize_ + this->sboxOutputSize_) + extWeighted_.size());
            if (possT[imposs] == 1)
                continue;
            else
                impossP.push_back(imposs);

        }
        //sat DC
        for (int i = 0; i < (1 << ((this->sboxInputSize_ + this->sboxOutputSize_) + weightnum_cnf)); i++){
            std::bitset<SBOX_LENGTH * 2> enumer = i;
            std::string imposs_cnf = enumer.to_string().substr(SBOX_LENGTH * 2 - (this->sboxInputSize_ + this->sboxOutputSize_) - weightnum_cnf,
                                                           (this->sboxInputSize_ + this->sboxOutputSize_) + weightnum_cnf);
            if (possT_cnf[imposs_cnf] == 1)
                continue;
            else
                impossP_cnf.push_back(imposs_cnf);

        }
    }

    sageInPath_ = path_ + "sage/input/" + std::to_string(this->ddtInputSize_) + "bits/";
    sageOutPath_ = path_ + "sage/output/" + std::to_string(this->ddtInputSize_) + "bits/";
    system(("mkdir -p " + sageInPath_).c_str());
    system(("mkdir -p " + sageOutPath_).c_str());
    sageInPath_ += name_ + ".sage";
    sageOutPath_ += name_ + ".txt";
    system(("touch " + sageInPath_).c_str());
    system(("touch " + sageOutPath_).c_str());

    impossPm_ = impossP;
    possPm_ = possP;
    possPm_cnf = possP_cnf;
    impossPm_cnf = impossP_cnf;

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
    file_save << "poly = Polyhedron ( vertices = points)\n";
    file_save << "for l in poly.inequality_generator(): \n";
    file_save << "    print(l)\n";
    file_save.close();
}

void SboxM::sage_ext() {
    std::system((std::string("sage ") + sageInPath_ + " > " + sageOutPath_).c_str());
    std::ifstream file_extract;
    file_extract.open(sageOutPath_);
    std::string temp;
    while (getline(file_extract, temp)) {
        std::string tt = "";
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
                char sign = temp[temp.find(i) + 2];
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
        std::vector<std::string> ts = utilities::split(tt, " ");
        for (const auto& i : ts) {
            tiq.push_back(std::stoi(i));
        }
        sageIneqs_.push_back(tiq);
    }
}

void SboxM::arxDiff() {
    std::vector<std::string> poss_p, imposs_p;
    std::unordered_map<std::string, int> poss_t;
    int const vecLen = 6;
    int counter = 0, threshold = pow(2,vecLen);
    while (counter < threshold) {
        std::bitset<vecLen> tempVec = counter;
        std::string tempVecStr = tempVec.to_string();

        if (tempVecStr[0] == tempVecStr[1] and tempVecStr[0] == tempVecStr[2]) {
            int tXor = stoi(std::to_string(tempVecStr[3])) ^ stoi(std::to_string(tempVecStr[4])) ^ stoi(std::to_string(tempVecStr[5]));
            if (stoi(std::to_string(tempVecStr[0])) == tXor) {
                if (this->mode_ == "DC")
                    tempVecStr += "0";
                poss_p.push_back(tempVecStr);
                poss_t[tempVecStr] = 1;
            }
        } else {
            if (this->mode_ == "DC")
                tempVecStr += "1";
            poss_p.push_back(tempVecStr);
            poss_t[tempVecStr] = 1;
        }
        counter++;
    }

    if (this->mode_ == "AS") {
        for (int i = 0; i < (1 << (vecLen)); i++) {
            std::bitset<vecLen> enumer = i;
            std::string imposs = enumer.to_string();
            if (poss_t[imposs] == 1)
                continue;
            else
                imposs_p.push_back(imposs);
        }
    } else if (this->mode_ == "DC") {
        for (int i = 0; i < (1 << (vecLen + 1)); i++) {
            std::bitset<vecLen + 1> enumer = i;
            std::string imposs = enumer.to_string();
            if (poss_t[imposs] == 1)
                continue;
            else
                imposs_p.push_back(imposs);
        }
    }
    impossPm_ = imposs_p;
    possPm_ = poss_p;
    arxSageGen();
}

void SboxM::arxLinear() {
    std::string path = path_;
    system(("mkdir -p " + path).c_str());
    std::vector<std::string> poss_p, imposs_p;
    std::unordered_map<std::string, int> poss_t;
    int const vecLen = 5;
    int counter = 0, threshold = pow(2,vecLen);
    while (counter < threshold) {
        std::bitset<vecLen> tempVec = counter;
        std::string tempVecStr = tempVec.to_string();

        int u = 4 * stoi(std::string(1, tempVecStr[1])) + 2 * stoi(std::string(1, tempVecStr[2])) + stoi(std::string(1, tempVecStr[3]));

        if (tempVecStr[0] == '0') {
            if (u == 7 and tempVecStr[4] == '1') {
                poss_p.push_back(tempVecStr);
                poss_t[tempVecStr] = 1;
            } else if (u == 0 and tempVecStr[4] == '0') {
                poss_p.push_back(tempVecStr);
                poss_t[tempVecStr] = 1;
            }
        } else if (tempVecStr[0] == '1') {
            if ((u == 0 or u == 3 or u == 5 or u == 6) and tempVecStr[4] == '1') {
                poss_p.push_back(tempVecStr);
                poss_t[tempVecStr] = 1;
            } else if ((u == 1 or u == 2 or u == 4 or u == 7) and tempVecStr[4] == '0') {
                poss_p.push_back(tempVecStr);
                poss_t[tempVecStr] = 1;
            }
        }
        counter++;
    }

    for (int i = 0; i < (1 << vecLen); i++) {
        std::bitset<vecLen> enumer = i;
        std::string imposs = enumer.to_string();
        if (poss_t[imposs] == 1)
            continue;
        else
            imposs_p.push_back(imposs);
    }
    impossPm_ = imposs_p;
    possPm_ = poss_p;
    arxSageGen();
}

void SboxM::arxSageGen() {
    std::string path = path_;
    system(("mkdir -p " + path).c_str());
    std::string sageIn = path + name_ + ".sage", sageOut = path + name_ + ".txt";
    system(("touch " + sageIn).c_str());
    system(("touch " + sageOut).c_str());
    std::ofstream file_save;
    file_save.open(sageIn);
    file_save << "points = [";
    for (int i = 0; i < possPm_.size(); ++i){
        file_save << '[';
        for (int j = 0; j < possPm_[i].size(); ++j){
            if (j != possPm_[i].size() - 1)
                file_save << possPm_[i][j] << ", ";
            else
                file_save << possPm_[i][j];
        }
        if (i != possPm_.size() - 1)
            file_save << ']' << ',' << "\n";
        else
            file_save << ']';
    }
    file_save << ']' << '\n';
    file_save << "poly = Polyhedron ( vertices = points)\n";
    file_save << "for l in poly.inequality_generator(): \n";
    file_save << "    print(l)\n";
    file_save.close();

    std::system((std::string("sage ") + sageIn + " > " + sageOut).c_str());

    std::vector<std::vector<int>> rtn;
    std::ifstream file_extract;
    file_extract.open(sageOut);
    std::string temp;
    while (getline(file_extract, temp)) {
        std::string tt = "";
        bool fl = false;
        for (auto i : temp) {
            if (i == '(')
                fl = true;
            else if (i == ')')
                fl = false;
            if (fl && i != '(' && i != ','){
                tt = tt + i;
            }
            if (i == '+'){
                int a = temp.find(i) + 2;
                if (temp[a + 1] == ' ')
                    tt = tt + " " + temp[a];
                else if (temp[a + 2] == ' ')
                    tt = tt + " " + temp[a] + temp[a + 1];
                else if (temp[a + 3] == ' ')
                    tt = tt + " " + temp[a] + temp[a + 1] + temp[a + 2];
                else if (temp[a + 4] == ' ')
                    tt = tt + " " + temp[a] + temp[a + 1] + temp[a + 2] + temp[a + 3];
            }
        }
        std::vector<int> tiq;
        std::vector<std::string> ts = utilities::split(tt, " ");
        for (const auto& i : ts) {
            tiq.push_back(std::stoi(i));
        }
        rtn.push_back(tiq);
    }
    this->sageIneqs_ = rtn;
}

void SboxM::trueTableGen() {
    std::vector<std::string> poss_p = possPm_;
    std::vector<std::string> imposs_p = impossPm_;
    std::vector<std::string> poss_p_cnf = possPm_cnf;

    std::ofstream file;
    std::string file_path = path_ + "trueTable/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    std::string file_path2 = path_ + "cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/";


    system(("mkdir -p " + file_path).c_str());
    system(("mkdir -p " + file_path2).c_str());


    file_path += name_ + ".csv";
    file_path2 += name_ + ".txt";


    system(("touch " + file_path).c_str());
    system(("touch " + file_path2).c_str());


    file.open(file_path, std::ios::out);
    int dim = possPm_[0].size();
    for (int i = 0; i < dim; ++i) {
        file << char(i + 65) << ",";
    }
    file << "," << "F0" << std::endl;

    for (auto & i : poss_p) {
        for (char j : i) {
            if (j == '0')
                file << 0 << ",";
            else if (j == '1')
                file << 1 << ",";
            else
                file << 'X' << ",";
        }
        file << "," << 1 << std::endl;
    }
    file.close();

    if (mode_ == "DC") {
        std::string file_path3 = path_ + "trueTable_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
        system(("mkdir -p " + file_path3).c_str());
        file_path3 += name_ + ".csv";
        system(("touch " + file_path3).c_str());


        file.open(file_path3, std::ios::out);
        int dim_cnf = possPm_cnf[0].size();
        for (int i = 0; i < dim_cnf; ++i) {
            file << char(i + 65) << ",";
        }
        file << "," << "F0" << std::endl;

        for (auto & i : poss_p_cnf) {
            for (char j : i) {
                if (j == '0')
                    file << 0 << ",";
                else if (j == '1')
                    file << 1 << ",";
                else
                    file << 'X' << ",";
            }
            file << "," << 1 << std::endl;
        }
        file.close();
    }

}

void SboxM::possBintoHex() {
    std::vector<std::string> possPmHex;
    for (auto & i : possPm_) {
        std::string hex;
        std::stringstream ss;
        ss << std::hex << stoi(i, nullptr, 2);
        ss >> hex;
        transform(hex.begin(), hex.end(), hex.begin(), ::toupper);
        possPmHex.push_back(hex);
    }

    std::ofstream file;
    std::string file_path = path_ + "possPmHex/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    system(("mkdir -p " + file_path).c_str());
    file_path += name_ + ".txt";
    system(("touch " + file_path).c_str());
    file.open(file_path, std::ios::out);
    for (auto hex : possPmHex) {
        file << hex << " ";
    }
    file.close();

    file_path = path_ + "poss/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    system(("mkdir -p " + file_path).c_str());
    file_path += name_ + ".txt";
    system(("touch " + file_path).c_str());
    file.open(file_path, std::ios::out);
    for (auto poss : possPm_) {
        file << poss << "\n";
    }
    file.close();

    file_path = path_ + "poss_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    system(("mkdir -p " + file_path).c_str());
    file_path += name_ + ".txt";
    system(("touch " + file_path).c_str());
    file.open(file_path, std::ios::out);
    for (auto poss : possPm_cnf) {
        file << poss << "\n";
    }
    file.close();

    file_path = path_ + "imposs_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    system(("mkdir -p " + file_path).c_str());
    file_path += name_ + ".txt";
    system(("touch " + file_path).c_str());
    file.open(file_path, std::ios::out);
    for (auto imposs : impossPm_cnf) {
        file << imposs << "\n";
    }
    file.close();


    file_path = path_ + "imposs/" + std::to_string(int(log2(sbox_.size()))) + "bits/";
    system(("mkdir -p " + file_path).c_str());
    file_path += name_ + ".txt";
    system(("touch " + file_path).c_str());

    this->impossPath = file_path;

    file.open(file_path, std::ios::out);
    //std::vector<int> impossV;
    for (auto imposs : impossPm_) {
        file << imposs << "\n";


        /*for (auto c : imposs) {
            if (c - '0' == 0) impossV.push_back(1);
            else if (c - '0' == 1) impossV.push_back(0);
        }
        sboxCnf.push_back(impossV);
        impossV.clear();*/

    }
    file.close();



}

void SboxM::sbox_cnf_red() {

    auto start_time = std::chrono::high_resolution_clock::now();

    std::string file_path;
    //使用optimal model
    file_path = path_ + "sbox_cnf_red/" + std::to_string(int(log2(sbox_.size()))) + "bits/"+ name_ +"/";
    system(("mkdir -p " + file_path).c_str());
    system(("rm -rf " + file_path + "*").c_str());
    std::string file_path_in,file_path_ex,file_path_type;
    file_path_in = file_path + "include.txt";
    system(("touch " + file_path_in).c_str());
    file_path_ex = file_path + "exclude.txt";
    system(("touch " + file_path_ex).c_str());
    file_path_type = file_path + "type";
    system(("touch " + file_path_type).c_str());

    //处理include
    // 打开输入文件
    std::ifstream inputFile;
    if (mode_ == "DC") {
        file_path = path_ + "poss_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }else if ( mode_ == "AS") {
        file_path = path_ + "poss/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }

    inputFile.open(file_path, std::ios::in);
    if (!inputFile.is_open()) {
        std::cerr << "Failed to open inputFile! include" << std::endl;

    }

    // 读取 inputFile 的内容
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(inputFile, line)) {
        // 移除可能的回车符（\r）
        line.erase(std::remove(line.begin(), line.end(), '\r'), line.end());
        lines.push_back(line);
    }
    inputFile.close();

    // 计算点数和维度
    int N = lines.size(); // 点数
    int n = lines.empty() ? 0 : lines[0].length(); // 维度
    int size = n;

    // 打开输出文件 outputFile
    std::ofstream outputFile;
    outputFile.open(file_path_type, std::ios::out);
    if (!outputFile.is_open()) {
        std::cerr << "Failed to create outputFile type!" << std::endl;

    }
    outputFile << "explicit binary";
    outputFile.close();

    outputFile.open(file_path_in, std::ios::out);
    if (!outputFile.is_open()) {
        std::cerr << "Failed to create outputFile include!" << std::endl;

    }

    // 写入第一行：点数 N 和维度 n
    outputFile << N << " " << n << std::endl;

    // 写入每行的点，用空格分隔（避免最后一个字符后多出空格）
    for (const auto& l : lines) {
        for (size_t i = 0; i < l.length(); ++i) {
            outputFile << l[i];
            if (i != l.length() - 1) { // 如果不是最后一个字符，写入空格
                outputFile << " ";
            }
        }
        outputFile << std::endl;
    }

    outputFile.close();



    //处理exclude
    // 打开输入文件
    if (mode_ == "DC") {
        file_path = path_ + "imposs_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }else if ( mode_ == "AS") {
        file_path = path_ + "imposs/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }

    inputFile.open(file_path, std::ios::in);
    if (!inputFile.is_open()) {
        std::cerr << "Failed to open inputFile exclude!" << std::endl;

    }

    // 读取 inputFile 的内容
    lines.clear();
    while (std::getline(inputFile, line)) {
        // 移除可能的回车符（\r）
        line.erase(std::remove(line.begin(), line.end(), '\r'), line.end());
        lines.push_back(line);
    }
    inputFile.close();

    // 计算点数和维度
     N = lines.size(); // 点数
     n = lines.empty() ? 0 : lines[0].length(); // 维度

    // 打开输出文件 outputFile

    outputFile.open(file_path_ex, std::ios::out);
    if (!outputFile.is_open()) {
        std::cerr << "Failed to create outputFile exclude!" << std::endl;

    }

    // 写入第一行：点数 N 和维度 n
    outputFile << N << " " << n << std::endl;

    // 写入每行的点，用空格分隔（避免最后一个字符后多出空格）
    for (const auto& l : lines) {
        for (size_t i = 0; i < l.length(); ++i) {
            outputFile << l[i];
            if (i != l.length() - 1) { // 如果不是最后一个字符，写入空格
                outputFile << " ";
            }
        }
        outputFile << std::endl;
    }

    outputFile.close();
    file_path = path_ + "sbox_cnf_red/" + std::to_string(int(log2(sbox_.size()))) + "bits/"+ name_ +"/";
    system(("bzip2 -c " + file_path_in + " > " + file_path + "include.bz2").c_str());
    system(("bzip2 -c " + file_path_ex + " > " + file_path + "exclude.bz2").c_str());

    system(("optimodel.boolean --cnf " + file_path).c_str());
    //system(("optimodel.boolean --cnf " + file_path).c_str());


    // 指定目录和文件名模式
    std::string directory = file_path; // 替换为你的目录路径
    //std::string pattern = "cnf.";

    // 查找匹配的文件
    std::string filename = find_matching_file(directory);
    if (filename.empty()) {
        std::cerr << "No matching file found in directory: " << directory << std::endl;
    }

    std::cout << "Found file: " << filename << std::endl;

    // 读取文件并生成 red_cnf

    std::vector<std::vector<int>> red_cnf = read_and_generate_red_cnf(filename, size);

    // 输出 red_cnf
    std::cout << "Generated red_cnf:" << std::endl;
    for (const auto& row : red_cnf) {
        for (int val : row) {
            std::cout << val << " ";
        }
        std::cout << std::endl;
    }


    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration =(double) std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count()/1000;

    std::cout << "CNF redcution time : " << duration << " s" << std::endl;
    std::cout <<  "\n***************** cnf reduction fininshed  ***************** "    <<std::endl;

    this->sboxCnf = red_cnf;

}

void SboxM::sbox_cnf_red_2() {


    auto start_time = std::chrono::high_resolution_clock::now();

    std::string outputFileName,inputFileName,optFileName;
    //使用arjun
    outputFileName = path_ + "sbox_cnf_red/" + std::to_string(int(log2(sbox_.size()))) + "bits/"+ name_ +"/";
    optFileName = path_ + "sbox_cnf_red/" + std::to_string(int(log2(sbox_.size()))) + "bits/"+ name_ +"/";
    system(("mkdir -p " + outputFileName).c_str());
    system(("rm -rf " + outputFileName + "*").c_str());

    outputFileName += "origin.cnf";
    optFileName += "opt.cnf";
    if (mode_ == "DC") {
        inputFileName = path_ + "imposs_cnf/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }else if ( mode_ == "AS") {
        inputFileName = path_ + "imposs/" + std::to_string(int(log2(sbox_.size()))) + "bits/" + name_ +".txt";
    }


    std::ifstream inputFile(inputFileName);
    std::ofstream outputFile(outputFileName);

    if (!inputFile.is_open()) {
        std::cerr << "Error: Could not open input file: " << inputFileName << std::endl;
    }

    if (!outputFile.is_open()) {
        std::cerr << "Error: Could not open output file: " << outputFileName << std::endl;
    }

    std::vector<std::string> lines;
    std::string line;
    size_t numVariables = 0;

    // 读取输入文件
    while (getline(inputFile, line)) {
        if (line.empty()) continue; // 跳过空行
        if (numVariables == 0) {
            numVariables = line.length(); // 确定变量数量
        } else if (line.length() != numVariables) {
            std::cerr << "Error: Inconsistent number of variables in line: " << line << std::endl;
        }
        lines.push_back(line);
    }

    // 写入CNF文件头
    outputFile << "p cnf " << numVariables << " " << lines.size() << std::endl;

    // 写入CNF子句
    for (const std::string &binaryLine: lines) {
        std::string cnfClause = binaryToCNF(binaryLine);
        outputFile << cnfClause << std::endl;
    }

    std::cout << "CNF file generated successfully: " << outputFileName << std::endl;

    system(("/usr/local/bin/arjun " + outputFileName + " " + optFileName ).c_str());

    std::vector<std::vector<int>> red_cnf = read_and_generate_red_cnf_2(optFileName, int(log2(sbox_.size()))*2);

    inputFile.close();
    outputFile.close();
    this->sboxCnf = red_cnf;

    auto end_time = std::chrono::high_resolution_clock::now();

    auto duration =(double) std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count()/1000;

    std::cout << "CNF redcution time : " << duration << " s" << std::endl;
    std::cout <<  "\n***************** cnf reduction fininshed  ***************** "    <<std::endl;

}



// ---------------------------------------------------------------------------
// split-count probability encoding (ported from NewEasyBClin SATSboxModel)
//
// For every non-zero DDT count d the weight is w = n - log2(d).
//  * power-of-two counts keep the exact integer weight;
//  * other counts use floor_alpha(w) (truncate to `splitPrecision_` decimals),
//    i.e. the paper's n - ceil_alpha(log2(d)); 2^(-weight) is then an upper
//    bound of the real probability.
// The scaled weight is split into
//  * an integer part, encoded in unary: (integerBits - k) zeros followed by k ones;
//  * a fractional part: one flag bit per distinct non-zero fractional value.
// Example GIFT: count 6 -> 1.415 -> code 0011 (3 unary bits + 1 fraction bit).
// PRESENT (counts 16/4/2) gives exactly the previous 000/011/111 encoding.
// ---------------------------------------------------------------------------
void SboxM::split_count_encoding() {
    const int n = this->sboxInputSize_;

    std::set<int> counts;
    for (int c : this->ddtProb_)
        if (c > 0) counts.insert(c);
    if (counts.empty())
        throw std::runtime_error("split-count: empty DDT for S-box " + name_);

    auto isPow2 = [](int v) { return v > 0 && (v & (v - 1)) == 0; };
    auto log2Int = [](int v) { int r = 0; while (v > 1) { v >>= 1; ++r; } return r; };

    cnfApproximate_ = false;
    for (int c : counts) cnfApproximate_ |= !isPow2(c);

    int decimalScale = 1;
    if (cnfApproximate_)
        for (int i = 0; i < splitPrecision_; ++i) decimalScale *= 10;

    std::map<int, int> targets; // count -> scaled (truncated) weight
    for (int c : counts) {
        int target;
        if (isPow2(c)) {
            target = (n - log2Int(c)) * decimalScale;
        } else {
            const long double weight = n - std::log2(static_cast<long double>(c));
            target = static_cast<int>(std::floor(std::nextafter(
                    weight * decimalScale, -std::numeric_limits<long double>::infinity())));
        }
        if (target < 0)
            throw std::runtime_error("split-count: negative weight for S-box " + name_);
        targets[c] = target;
    }

    int integerBits = 0;
    std::set<int> fractions;
    for (const auto &entry : targets) {
        integerBits = std::max(integerBits, entry.second / decimalScale);
        if (const int fraction = entry.second % decimalScale) fractions.insert(fraction);
    }

    std::vector<int> weights(integerBits, decimalScale);
    weights.insert(weights.end(), fractions.begin(), fractions.end());

    splitCode_.clear();
    for (const auto &entry : targets) {
        const int integer = entry.second / decimalScale;
        std::string code(integerBits - integer, '0');
        code.append(integer, '1');
        for (int fraction : fractions)
            code.push_back(fraction == entry.second % decimalScale ? '1' : '0');
        splitCode_[entry.first] = code;
    }

    // Reduce the common factor of the scale and all coefficients.
    int g = decimalScale;
    for (int w : weights) g = std::gcd(g, w);
    cnfWeightScale_ = decimalScale / g;
    for (int &w : weights) w /= g;
    cnfWeights_ = weights;
    weightnum_cnf = static_cast<int>(weights.size());

    if (this->sboxInputSize_ + this->sboxOutputSize_ + weightnum_cnf > 2 * SBOX_LENGTH - 2)
        throw std::runtime_error("split-count: extended S-box truth table of " + name_ +
                                 " is too wide for the CNF enumeration");

    std::cout << "[split-count] S-box " << name_ << " : weight_scale " << cnfWeightScale_
              << ", approximate " << cnfApproximate_ << ", coefficients";
    for (int w : cnfWeights_) std::cout << " " << w;
    std::cout << std::endl;
    for (const auto &entry : splitCode_)
        std::cout << "[split-count]   count " << entry.first << " -> code " << entry.second
                  << " (weight " << static_cast<double>(targets[entry.first]) / decimalScale << ")" << std::endl;
}
