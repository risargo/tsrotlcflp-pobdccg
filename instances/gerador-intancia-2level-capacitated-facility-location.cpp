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

#include <ilcplex/ilocplex.h>

ILOSTLBEGIN;
int nk;                        // potential facilities level two - factores
int nj;                        // potential facilities level one - depots
int ni;                        // customers
vector <double> f1;            // fixed costs f_k - factores
vector <double> f2;            // fixed costs f_j - depots
vector <double> Q;             // capacity costs Q_j
vector <double> B;             // capacity costs B_k
vector <double> dd;            // nominal demand _d_i
vector <double> dde;           // deviation demand ~d_i
vector <vector<double> > c1;   // transportation costs c_jk
vector <vector<double> > c2;   // transportation costs c_ij
double Gamma;                  // uncertainty budge 
double ex;
char name[250];
char buffer[1000];
//======================================================
//     
//======================================================
void help(const char * errormsg);
void writting_content (int nk, int nj, int ni, int Gamma, int classe, int type);
//===========================================================================
//     
//===========================================================================
int main(int argc, char* argv[]){
    if (argc < 1){
        help("");
    }  
    //DAT d;
    //======================
    //      
    //======================
    //srand(15);
    srand(70); //time(NULL) 30 40 70
    int type =0; int classe = 0; float a = 0;
    type = 5;
    //for(int i =0; i < 5; ++i){
        //classe = 0;
        //type = type + 1;
        for(int j = 2; j <= 5; ++j){
            classe = classe +1; 
            //a = 0;
            //for(int k =0; k < 10; ++k){
                //a = a + 0.1;
                nk = 70;
                nj = 70;
                ni = 70;
                Gamma = floor(1.0*ni);
                cout << "Criando instâncias......" << type  <<classe << endl;
                writting_content (nk,nj,ni,Gamma,classe,type);
                cout << "Terminou ......" << endl;
            //}
        }
    //}
    return 0; 
}
//==============
//
//==============
void help(const char * errormsg){
    cout << errormsg << endl;
    cout << "./exec [data file name] " << endl;
    cout << endl;
    exit(1); 
}

//==============
//
//==============    
void writting_content (int nk, int nj, int ni, int Gamma, int classe , int type){
    char name[50];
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
    f1 = vector <double> (nk);
    f2 = vector <double> (nj);
    B =  vector <double> (nk);
    Q =  vector <double> (nj); 
    c1 = vector<vector <double > >(ni,vector<double>(nj));
    c2 = vector<vector <double > >(nj,vector<double>(nk));
    
    int gamma2 = (Gamma*100)/ni;
    sprintf(name, "class%d-%d-%d-%d-type0%d-gamma%d.txt",classe,nk,nj,ni,type,gamma2);
    ofstream ofile(name);
    if (!ofile.is_open()){
        cout <<"couldn't find input file\n";
    }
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

}
