#include <iostream>
#include <iomanip>
#include <fstream>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cmath>
#include <time.h>
#include <vector>


using namespace std;

#include <limits>
#include <stdexcept>
#include <string>
#include <sstream>
// Generate the three manuscript-associated classes (legacy classes 3--5).
// The original sampling distributions are retained.
void writting_content(int nk, int nj, int ni, int Gamma, int classe,
                      int type, int percentage);

static int parse_int(const char* arg, int minimum) {
    size_t consumed = 0;
    const string value(arg);
    long long n = stoll(value, &consumed);
    if (consumed != value.size() || n < minimum ||
        n > numeric_limits<int>::max())
        throw invalid_argument("Invalid integer: " + value);
    return static_cast<int>(n);
}

int main(int argc, char* argv[]) {
    try {
        if (argc == 2 && string(argv[1]) == "--help") {
            cout << "Usage: ./generator N [seed]\n"
                 << "       ./generator K J I [seed]\n";
            return 0;
        }
        int nk, nj, ni, seed = 70;
        if (argc == 2 || argc == 3) {
            nk = nj = ni = parse_int(argv[1], 1);
            if (argc == 3) seed = parse_int(argv[2], 0);
        } else if (argc == 4 || argc == 5) {
            nk = parse_int(argv[1], 1);
            nj = parse_int(argv[2], 1);
            ni = parse_int(argv[3], 1);
            if (argc == 5) seed = parse_int(argv[4], 0);
        } else {
            throw invalid_argument("Usage: ./generator N [seed] or ./generator K J I [seed]");
        }
        srand(static_cast<unsigned>(seed));
        for (int type = 1; type <= 5; ++type) {
            for (int classe = 3; classe <= 5; ++classe) {
                for (int percentage = 10; percentage <= 100; percentage += 10) {
                    int Gamma = static_cast<int>((1LL * percentage * ni) / 100);
                    writting_content(nk, nj, ni, Gamma, classe, type, percentage);
                }
            }
        }
        cout << "Generated 150 instances for " << nk << "-" << nj << "-" << ni
             << " (seed " << seed << ").\n";
        return 0;
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << endl;
        return 1;
    }
}

void writting_content (int nk, int nj, int ni, int Gamma, int classe, int type, int percentage){
    char buffer[1000];


    vector <double> f2;            // fixed costs f_k - factores
    vector <double> f1;            // fixed costs f_j - depots
    vector <double> Q;             // capacity costs Q_j
    vector <double> B;             // capacity costs B_k
    vector <double> dd;            // nominal demand _d_i
    vector <double> dde;           // deviation demand ~d_i
    vector <vector<double> > c1;   // transportation costs c_ij
    vector <vector<double> > c2;   // transportation costs c_jk
    
    dd = vector <double> (ni);
    dde = vector <double> (ni);
    f1 = vector <double> (nj);
    f2 = vector <double> (nk);
    B =  vector <double> (nk);
    Q =  vector <double> (nj); 
    c1 = vector<vector <double > >(ni,vector<double>(nj));
    c2 = vector<vector <double > >(nj,vector<double>(nk));
    
    ostringstream filename;
    filename << "class" << (classe - 2) << "-" << nk << "-" << nj << "-" << ni
             << "-type" << setfill('0') << setw(2) << type
             << "-gamma" << percentage << ".txt";
    ofstream ofile(filename.str().c_str());
    if (!ofile) throw runtime_error("Cannot open " + filename.str());
    ofile << nk << endl;
    ofile << nj << endl;
    ofile << ni << endl;
    ofile << Gamma << endl;
    
    //-------------------------
    // nominal demand dd_i, deviation  dde_i
    //-------------------------
    for (int i = 0; i < ni; i++) {
        double demand = ((double) rand() / ((double)RAND_MAX + 1)) * (10-1+1) + 10;
        dd[i] = demand;
        double alfa = (rand() % 5)/10.0 + 0.1;
        dde[i] = alfa*dd[i];
        sprintf (buffer,"%3.4f %8.4f\n", dd[i], dde[i]);
        ofile << buffer;
    } 
    
    //-------------------------
    // fixed cost (f2_k)
    //-------------------------
    for (int k = 0; k < nk; k++) {
        //double custf1 = rand() % 10001 + 20000 ;
        double custf2 = ((double) rand() / ((double)RAND_MAX + 1)) * (10000) + 20000;
        f2[k] = custf2;
        sprintf (buffer,"%3.4f \n", f2[k]);
        ofile << buffer;
    }
    
    //-------------------------
    // fixed cost (f1_j)
    //-------------------------
    for (int j = 0; j < nj; j++) {
        //double custf1 = rand() % 4001 + 8000 ;
         double custf1 = ((double) rand() / ((double)RAND_MAX + 1)) * (4000) + 8000;
        f1[j] = custf1;
        sprintf (buffer,"%3.4f \n", f1[j]);
        ofile << buffer;
    }
    
    //-------------------------
    //chosen class
    //-------------------------
    if(classe == 1){
        //-------------------------
        // ransportation cost (c1_ij) 
        //-------------------------
        for (int i = 0; i < ni; i++) {
            for (int j = 0; j < nj; j++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10-1+1) + 55;
                c1[i][j] = cc;  //cout << "c1 = "<<  c1[i][j] << endl;
                sprintf (buffer,"%3.4f ", c1[i][j]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }
        //-------------------------
        // ransportation cost (c2_ij
        //-------------------------
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10) + 35;
                c2[j][k] = cc; //cout << "c2 = "<<  c2[j][k] << endl;
                sprintf (buffer,"%3.4f ", c2[j][k]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }      
        //-------------------------
        // maximal allowable capacity (B_k) 
        //-------------------------
        double sumd = 0; double sumP = 0;
        double sumB = 0;
        for (int i = 0; i < ni; i++) sumd += dd[i] +dde[i]; //cout << "sumd  = "<<  sumd  << endl;
        sumP = sumd/nj; //cout << "sumP  = "<<  sumP  << endl;
        sumB = sumd/nk; //cout << "sumB  = "<<  sumB  << endl;
        for (int k = 0; k < nk; k++) {
            double Bk = ((double) rand() / ((double)RAND_MAX + 1)) * (3*sumB) + 2*sumB;
            B[k] = Bk;
            sprintf (buffer,"%3.4f \n", B[k]);
            ofile << buffer;
        }
        //-------------------------
        // maximal allowable capacity (Q_j)
        //-------------------------
        for (int j = 0; j < nj; j++) {
            double Qj = ((double) rand() / ((double)RAND_MAX + 1)) * (3*sumP) + 2*sumP;
            Q[j] = Qj;
            sprintf (buffer,"%3.4f \n", Q[j]);
            ofile << buffer;
        }
    }
    else if(classe == 2){
        //-------------------------
        // ransportation cost (c1_ij) 
        //-------------------------
        for (int i = 0; i < ni; i++) {
            for (int j = 0; j < nj; j++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10) + 55;
                c1[i][j] = cc;  //cout << "c1 = "<<  c1[i][j] << endl;
                sprintf (buffer,"%3.4f ", c1[i][j]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }
        //-------------------------
        // ransportation cost (c2_ij
        //-------------------------
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10) + 35;
                c2[j][k] = cc; //cout << "c2 = "<<  c2[j][k] << endl;
                sprintf (buffer,"%3.4f ", c2[j][k]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }      
        //-------------------------
        // maximal allowable capacity (B_k) 
        //-------------------------
        double sumd = 0; double sumP = 0;
        double sumB = 0;
        for (int i = 0; i < ni; i++) sumd += dd[i]; //cout << "sumd  = "<<  sumd  << endl;
        sumP = sumd/nj; //cout << "sumP  = "<<  sumP  << endl;
        sumB = sumd/nk; //cout << "sumB  = "<<  sumB  << endl;
        for (int k = 0; k < nk; k++) {
            double Bk = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumB) + 5*sumB;
            B[k] = Bk;
            sprintf (buffer,"%3.4f \n", B[k]);
            ofile << buffer;
        }
        //-------------------------
        // maximal allowable capacity (Q_j)
        //-------------------------
        for (int j = 0; j < nj; j++) {
            double Qj = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumP) + 5*sumP;
            Q[j] = Qj;
            sprintf (buffer,"%3.4f \n", Q[j]);
            ofile << buffer;
        }
    }
    else if(classe == 3){
        //-------------------------
        // ransportation cost (c1_ij) 
        //-------------------------
        for (int i = 0; i < ni; i++) {
            for (int j = 0; j < nj; j++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (200) + 800;
                c1[i][j] = cc;  //cout << "c1 = "<<  c1[i][j] << endl;
                sprintf (buffer,"%3.4f ", c1[i][j]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }
        //-------------------------
        // ransportation cost (c2_ij
        //-------------------------
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10) + 35;
                c2[j][k] = cc; //cout << "c2 = "<<  c2[j][k] << endl;
                sprintf (buffer,"%3.4f ", c2[j][k]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }      
        //-------------------------
        // maximal allowable capacity (B_k) 
        //-------------------------
        double sumd = 0; double sumP = 0;
        double sumB = 0;
        for (int i = 0; i < ni; i++) sumd += dd[i]; //cout << "sumd  = "<<  sumd  << endl;
        sumP = sumd/nj; //cout << "sumP  = "<<  sumP  << endl;
        sumB = sumd/nk; //cout << "sumB  = "<<  sumB  << endl;
        for (int k = 0; k < nk; k++) {
            double Bk = ((double) rand() / ((double)RAND_MAX + 1)) * (10*sumB) + 15*sumB;
            B[k] = Bk;
            sprintf (buffer,"%3.4f \n", B[k]);
            ofile << buffer;
        }
        //-------------------------
        // maximal allowable capacity (Q_j)
        //-------------------------
        for (int j = 0; j < nj; j++) {
            double Qj = ((double) rand() / ((double)RAND_MAX + 1)) * (10*sumP) + 15*sumP;
            Q[j] = Qj;
            sprintf (buffer,"%3.4f \n", Q[j]);
            ofile << buffer;
        }
    }
    else if(classe == 4){
        //-------------------------
        // ransportation cost (c1_ij) 
        //-------------------------
        for (int i = 0; i < ni; i++) {
            for (int j = 0; j < nj; j++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (50) + 50;
                c1[i][j] = cc;  //cout << "c1 = "<<  c1[i][j] << endl;
                sprintf (buffer,"%3.4f ", c1[i][j]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }
        //-------------------------
        // ransportation cost (c2_ij
        //-------------------------
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (50) + 50;
                c2[j][k] = cc; //cout << "c2 = "<<  c2[j][k] << endl;
                sprintf (buffer,"%3.4f ", c2[j][k]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }      
        //-------------------------
        // maximal allowable capacity (B_k) 
        //-------------------------
        double sumd = 0; double sumP = 0;
        double sumB = 0;
        for (int i = 0; i < ni; i++) sumd += dd[i]; //cout << "sumd  = "<<  sumd  << endl;
        sumP = sumd/nj; //cout << "sumP  = "<<  sumP  << endl;
        sumB = sumd/nk; //cout << "sumB  = "<<  sumB  << endl;
        for (int k = 0; k < nk; k++) {
            double Bk = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumB) + 5*sumB;
            B[k] = Bk;
            sprintf (buffer,"%3.4f \n", B[k]);
            ofile << buffer;
        }
        //-------------------------
        // maximal allowable capacity (Q_j)
        //-------------------------
        for (int j = 0; j < nj; j++) {
            double Qj = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumP) + 5*sumP;
            Q[j] = Qj;
            sprintf (buffer,"%3.4f \n", Q[j]);
            ofile << buffer;
        }
    }
    else if(classe == 5){
        //-------------------------
        // ransportation cost (c1_ij) 
        //-------------------------
        for (int i = 0; i < ni; i++) {
            for (int j = 0; j < nj; j++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (200) + 800;
                c1[i][j] = cc;  //cout << "c1 = "<<  c1[i][j] << endl;
                sprintf (buffer,"%3.4f ", c1[i][j]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }
        //-------------------------
        // ransportation cost (c2_ij
        //-------------------------
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                double cc = ( (double) rand() / ((double)RAND_MAX + 1)) * (10) + 35;
                c2[j][k] = cc; //cout << "c2 = "<<  c2[j][k] << endl;
                sprintf (buffer,"%3.4f ", c2[j][k]);
                ofile << buffer;
            }
            sprintf (buffer,"\n");
            ofile << buffer;
        }      
        //-------------------------
        // maximal allowable capacity (B_k) 
        //-------------------------
        double sumd = 0; double sumP = 0;
        double sumB = 0;
        for (int i = 0; i < ni; i++) sumd += dd[i]; //cout << "sumd  = "<<  sumd  << endl;
        sumP = sumd/nj; //cout << "sumP  = "<<  sumP  << endl;
        sumB = sumd/nk; //cout << "sumB  = "<<  sumB  << endl;
        for (int k = 0; k < nk; k++) {
            double Bk = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumB) + 5*sumB;
            B[k] = Bk;
            sprintf (buffer,"%3.4f \n", B[k]);
            ofile << buffer;
        }
        //-------------------------
        // maximal allowable capacity (Q_j)
        //-------------------------
        for (int j = 0; j < nj; j++) {
            double Qj = ((double) rand() / ((double)RAND_MAX + 1)) * (5*sumP) + 5*sumP;
            Q[j] = Qj;
            sprintf (buffer,"%3.4f \n", Q[j]);
            ofile << buffer;
        }
    }
    else{
        cout << "O valor nao corresponde a uma classe!" << endl;
    }  

    ofile.close();
    if (!ofile) throw runtime_error("Cannot write " + filename.str());
}
