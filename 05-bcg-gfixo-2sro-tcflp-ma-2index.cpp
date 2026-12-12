//===================================================
// Two-level facility location problem
// Authors: Débora Ribeiro - deboralvesribeiro@gmail.com 
//          Ricardo Camargo - risargo@gmail.com
//          Gilberto Miranda - gilbertomirandajr@gmail.com
// C&CG- Column and constraint generation 
//===================================================
//The Markowitz tolerance is used to limit numerical error in the simplex algorithm. Specifically, larger values reduce the error introduced in the simplex basis factorization. A larger value may avoid numerical problems in rare situations, but it will also harm performance.


#include <iostream> 
#include <iomanip>
#include <fstream>
#include <vector>
#include <cmath>
#include <sstream>
using namespace std;
#include <ilcplex/ilocplex.h>
#define EPSILON 1e-08
ILOSTLBEGIN


// ==============================================
// data structure 
// ==============================================

typedef struct{
    int nk;                         // potential facilities level 2 (factory)
    int nj;                         // potential facilities level 1 (CD)
    int ni;                         // customers (clientes)
    int njk;
    int nij;
    vector <double> d;              // demands d_i 
    vector <double> dn;             // nominal demands dn_i
    vector <double> dd;             // deviations demand  dd_i
    vector <double> f1;             // fixed costs f_k
    vector <double> f2;             // fixed costs f_j
    vector <vector<double> > c1;    // transportation costs c1_ij
    vector <vector<double> > c2;    // transportation costs c2_jk
    vector <double> Q;              // maximal allowed capacity Q_k
    vector <double> B;              // maximal allowed capacity B_j
    int Gamma;                      // uncertainty budget 
    double ex;
    char name[250];
} DAT;
// ==============================================
// struct of mp and sp
// ==============================================
typedef struct{ 
    IloNum sup;
    IloNum ub;
    IloNum lb;
    IloNum old_lb;
    IloNum old_ub;
    IloNum gap; 
    IloNum maxD;
    IloNum nl;
    IloTimer *crono;
    IloEnv env;                            
    IloCplex cplex;
    IloModel mod;                          
    IloNumVarArray y;
    IloNumVarArray z;
    IloNumVarArray v;
    IloNumVarArray x;
    IloNumVar eta;
    IloNumArray _z;
    IloNumArray _y;
    IloNumArray _zc;     // core point
    IloNumArray _yc;     // core point
    IloObjective mpof;
    IloRangeArray constraintssystems3;
    IloRangeArray constraintssystems4;
    IloRangeArray constraintssystems5;
    IloRangeArray constraintssystems6;
    IloRangeArray constraintssystems7;
    IloRangeArray constraintssystems8;
    IloRangeArray cuts_benders;
    IloNumArray rhsd; 
    IloNumArray _lbs;    
    IloNumArray _rbs;
} MP_CPX_DAT;	

typedef struct{ 
    IloTimer *crono;
    IloEnv env;                            
    IloCplex cplex;
    IloModel mod; 
    IloNumVarArray g;
    IloNumVarArray u;
    IloNumVarArray w;
    IloNumVarArray pi;
    IloNumVarArray alfa;
    IloNumVarArray gamma;
    IloNumVarArray lambda;
    IloNumArray _g;
    IloNumArray _coef_alfa;
    IloNumArray _coef_gamma;
    IloNumArray _coef_lambda;  
    IloObjective spof;
    IloNumArray _u; 
    IloNumArray _w;
    IloNumArray _pi;
    IloNumArray _alfa;
    IloNumArray _gamma; 
    IloNumArray _lambda;
    IloObjective spMof;
    IloNumArray BigM;
    IloRangeArray constraintsBigM1;
    //IloRangeArray constraintsBigM2;
} SP_CPX_DAT;

void help();
void read_data(char name[],DAT &d);                                       
void create_model_mp(DAT &d, MP_CPX_DAT &mp);
void create_model_spM(DAT &d, SP_CPX_DAT &spM);
void create_model_sp(DAT &d, SP_CPX_DAT &sp);

void solve_mp(DAT &d, MP_CPX_DAT &mp);
void solve_spM(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &spM);
void solve_sp(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp, SP_CPX_DAT &spM);

void solve_spMpapadakos(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &spM);
void solve_papadakos(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp, SP_CPX_DAT &spM);
void iniciatilization(DAT &d, MP_CPX_DAT & mp);
void add_n_cuts_benders(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp);
void Print_solution(DAT &d,MP_CPX_DAT &mp, SP_CPX_DAT &sp);
// ============================================================================================

// main program
// ============================================================================================
IloNum iter;
IloNum nobb;
IloNum totalTime;
IloNum TimeMaster;
IloNum TimeMasterTotal;
IloNum TimeMasterInicial;

int main ( int argc,  char *argv[]){
    // ===============
    // dat
    // ===============  
    DAT d;
    if (argc < 2){
        help();
    }
    d.ex = (argc > 2) ? atof(argv[2]) : 1.0;
    read_data(argv[1],d);
    int warm = (argc > 3) ? atoi(argv[3]) : 1;  // Warm start? (1) yes (0) No
    int papacut = (argc > 4) ? atoi(argv[4]) : 1;  // papadakos ? (1) yes (0) No
    int hotpapacut = (argc > 5) ? atoi(argv[5]) : 0;  // papadakos ? (1) yes (0) No

    // ===============
    // cplex environment
    // ===============
    MP_CPX_DAT mp;
    SP_CPX_DAT sp;
    SP_CPX_DAT spM;
    try {
        IloTimer crono(mp.env);
        mp.crono = &crono;
        create_model_mp(d, mp);
        create_model_spM(d, spM);
        create_model_sp(d, sp);
        
        //==========
        // inicialization
        //==========
        bool stop = false;
        IloNum delta_lb;
        // core point
        if( papacut == 1 or hotpapacut){
            for(int k=1; k<= d.nk; ++k){
                mp._zc[k-1] = 0.5;
            }
            for(int j=1; j<= d.nj; ++j){
                mp._yc[j-1] = 0.5;
            }
        }
        iniciatilization(d, mp);
        
        crono.start();
        
        //==========
        // Hot start
        //==========
        //printf("\n *** warm start ***\n");
        //char name [30];  
        if (warm == 1){
            //printf(" \n warm start \n");
            IloConversion conv_z(mp.env, mp.z, ILOFLOAT);
            mp.mod.add(conv_z);

            IloConversion conv_y(mp.env, mp.y, ILOFLOAT);
            mp.mod.add(conv_y);
            
            
            while ((stop == false) && (iter < 10)){
                if(hotpapacut == 1 ){
                    //=========
                    // solve papadakos
                    //=========
                    solve_spMpapadakos(d, mp,spM);
                    solve_papadakos(d, mp, sp, spM);
                    //=========
                    // dual cut
                    //=========
                    //add_n_cuts_benders(d, mp, sp);
                    //=========
                    // setBounds/scenáriro
                    //=========
                    for(int i =1; i <= d.ni ; ++i){
                        mp._rbs[i-1] = (-1.0)*(d.dn[i] + d.dd[i]*sp._g[i-1]);
                    }
                    mp.constraintssystems4.setBounds(mp._lbs, mp._rbs);
                }
                //=========
                // solve mp
                //=========
                solve_mp(d, mp);
                
                /*printf ("\nj: \n");
                for (int j = 1; j <= d.nj; ++j ){
                    //if( mp._y[j-1] == 1.0){
                    if(mp._y[j-1] > 0.0 and mp._y[j-1] <= 1.0){
                        //mp._y[j-1] = mpccg._y[j-1];
                        //printf (" %2d %5.2f\n",j, mp._y[j-1]);
                        printf (" %4d : %2.2f",j, mp._y[j-1]);
                    }
                }
                printf ("\nk: \n");
                for (int k = 1; k <= d.nk; ++k ){
                    //printf (" %2d \n",k);
                    //if(mp._z[k-1] !=10){
                    if(mp._z[k-1] > 0.0 and mp._z[k-1] <= 1.0){
                    //if(mp._z[k-1] == 1.0){
                        //printf (" %2d",k);
                        //mp._z[k-1] = mpccg._z[k-1];
                        printf (" %4d :%2.2f",k,mp._z[k-1]);
                    }
                }
                printf ("\n");*/
                //=========
                // solve sp
                //=========
                solve_spM(d, mp, spM);
                solve_sp(d, mp, sp, spM);
                //=========
                // dual cut
                //=========
                //add_n_cuts_benders(d, mp, sp);
                //=========
                // setBounds/scenáriro
                //=========
                for (int i = 1; i <= d.ni; ++i ){
                    mp._rbs[i-1] =  -1.0*(d.dn[i] + d.dd[i]*sp._g[i-1]);
                }
                mp.constraintssystems4.setBounds(mp._lbs,mp._rbs);
                //=========
                // 
                //=========
                if(hotpapacut == 1 or papacut==1){
                    //==========
                    // core point 
                    //==========
                    for(int k=1; k<= d.nk; ++k){
                        mp._zc[k-1] = 0.5*(mp._zc[k-1] + mp._z[k-1]);
                    }
                    for(int j=1; j<= d.nj; ++j){
                        mp._yc[j-1] = 0.5*(mp._yc[j-1] + mp._y[j-1]);
                    }
                }
                
                ++iter;    
                delta_lb = (mp.lb - mp.old_lb)/mp.lb; //IloAbs
                //printf ("\nhot %5.0f | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f\n",iter, mp.lb, mp.old_lb, 100*delta_lb,TimeMaster, crono.getTime());

                stop = (delta_lb < EPSILON) ? true : false;
                mp.old_lb = mp.lb;
                
                /*FILE *arquivo1;
                arquivo1=fopen("05-testesCondor-bcg-gfixo-result-completo-2stge-ro-cflp.txt","aw+");
                if(arquivo1 == NULL){
                    printf("Não foi possivel abrir o arquivo1");
                    exit(0);
                }
                fprintf (arquivo1,"hot %5.0f | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f\n",iter, mp.lb, mp.old_lb, mp.gap,TimeMaster, crono.getTime());
                fclose(arquivo1);*/
            }           
            mp.mod.remove(conv_z);
            mp.mod.remove(conv_y);

	}
	
	
        // ===============
        // main loop 
        // ===============  
        //printf("\n *** Main loop *** \n");
        while(mp.gap > EPSILON){ // and crono.getTime() <= 21600 ){
            if( papacut == 1 ){
                //=========
                // solve papadakos
                //=========
                solve_spMpapadakos(d, mp, spM); 
                solve_papadakos(d, mp, sp,spM);
                //=========
                // dual cut
                //=========
                add_n_cuts_benders(d, mp, sp);
            }
            // ===========
            // mp
            // ===========
            TimeMasterInicial = crono.getTime();
            solve_mp(d, mp);              
            TimeMaster = (crono.getTime() - TimeMasterInicial);
            TimeMasterTotal += TimeMaster;
            nobb += mp.cplex.getNnodes();
            
            //=========
            // solve sp
            //=========
            solve_spM(d, mp, spM);
            solve_sp(d, mp, sp,spM);
            //=========
            // dual cut
            //=========
            add_n_cuts_benders(d, mp, sp);
            //=========
            // setBounds/scenáriro
            //=========
            
            /*for (int i = 1; i <= d.ni; ++i ){
                mp._rbs[i-1] =  -1.0*(d.dn[i] + d.dd[i]*sp._g[i-1]);
            }
            mp.constraintssystems4.setBounds(mp._lbs,mp._rbs);*/
            
            //=========
            // 
            //=========
            if( papacut == 1 ){
                //==========
                // core point 
                //==========
                for(int k=1; k<= d.nk; ++k){
                    mp._zc[k-1] = 0.5*(mp._zc[k-1] + mp._z[k-1]);
                }
                for(int j=1; j<= d.nj; ++j){
                    mp._yc[j-1] = 0.5*(mp._yc[j-1] + mp._y[j-1]);
                }
            }
            
            //=========
            // 
            //=========
            //mp.old_ub = mp.ub;
            mp.ub = mp.ub > mp.sup ? mp.sup : mp.ub;
            
            mp.gap = (mp.ub - mp.lb)/mp.ub;            
            ++iter;
            totalTime = crono.getTime();
            //printf ("bcg gfixo %5.0f |%5.0f | %8.2f | %8.2f | %8.2f | %8.2f\n",iter , nobb, mp.lb, mp.ub, 100*mp.gap, totalTime);
            /*
            FILE *arquivo1;
            arquivo1=fopen("05-testesCondor-bcg-gfixo-result-completo-2stge-ro-cflp.txt","aw+");
            if(arquivo1 == NULL){
                printf("Não foi possivel abrir o arquivo1");
                exit(0);
            }
            fprintf (arquivo1,"bcg %5.0f |%5.0f | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f \n",iter , nobb, mp.lb, mp.ub, 100*mp.gap, TimeMaster, totalTime);
            fclose(arquivo1);*/        
        }
            /*FILE *arquivo1;
            //arquivo1=fopen("02-ccg-result-completo-2stge-ro-cflp.txt","aw+");
            arquivo1=fopen("05-testesCondor-bcg-gfixo-result-completo-2stge-ro-cflp.txt","aw+"); 
            fprintf (arquivo1," nk = %3d, nj = %3d, ni = %3d, Gamma = %3d\n\n", d.nk, d.nj, d.ni , d.Gamma);
            fclose(arquivo1);*/
            
        Print_solution(d,mp,sp);
    }
    catch (IloException& ex) {                                   
        cerr << "Error: " << ex << endl;
    }
    return 0;
}
// ============================================================================================
// ============================================================================================

// ==============================
// function help
// ==============================
void help(){
  cout << endl << endl << "exec [data file] [ex fixed costs] \n " << endl;
  exit(1);
}

// ==============================
// read data
// ==============================
void read_data(char name[], DAT &d){     
    ifstream arq(name);
    if (!arq.is_open()){
            help();
    }
    strcpy(d.name, name);
    arq >> d.nk;
    arq >> d.nj;
    arq >> d.ni;
    d.njk = d.nj*d.nk;
    d.nij = d.ni*d.nj;

    //printf (" nk = %3d, nj = %3d, ni = %3d \n", d.nk, d.nj, d.ni); 
  
    d.f1 = vector<double>(d.nj + 1,0.0);
    d.f2 = vector<double>(d.nk + 1,0.0);
    d.d = vector<double>(d.ni + 1,0.0);
    d.dn = vector<double>(d.ni + 1,0.0);
    d.dd = vector<double>(d.ni + 1,0.0);
    d.c1 = vector<vector <double > >(d.ni + 1,vector<double>(d.nj +1));
    d.c2 = vector<vector <double > >(d.nj + 1,vector<double>(d.nk +1));
    d.Q = vector<double>(d.nj + 1,0.0);
    d.B = vector<double>(d.nk + 1,0.0);
    
    //Budget 
    arq >> d.Gamma;
    //printf (" Gamma = %3d\n", d.Gamma);           
    for (int i = 1; i <= d.ni; i++) {
        arq >> d.d[i];
        d.dn[i] = d.d[i];
        arq >> d.dd[i];
        //printf (" d, dn, dd  = %3.2f %3.2f %3.2f \n", d.d[i],d.dn[i], d.dd[i]);         
    } 

    // fixed costs facility k
    for (int k = 1; k <= d.nk; ++k){
        arq >> d.f2[k];
    }
    
    // fixed costs facility j
    for (int j = 1; j <= d.nj; ++j){
        arq >> d.f1[j];
        //printf (" f1 = %3.2f f2 = %3.2f \n", d.f1[j],d.f2[j]);
        
    }    
    // transportation costs ij;
    for (int i = 1; i <= d.ni; ++i){
        for (int j = 1; j <= d.nj; ++j){
            arq >> d.c1[i][j];
            //printf ("i %d j %d , c1 = %3.2f \n",i, j, d.c1[i][j]);
        }
    }

    // transportation costs jk;
    for (int j = 1; j <= d.nj; ++j){
        for (int k = 1; k <= d.nk; ++k){
            arq >> d.c2[j][k];
            //printf ("j %d k %d , c12 = %3.2f \n", j, k,d.c2[j][k]);
        }
        
    }

    // capacity facility k
    for (int k = 1; k <= d.nk; ++k){
        arq >> d.B[k];
        //printf (" B[%d] = %3.2f \n", k, d.B[k]);
    }
        
    // capacity facility J
    for (int j = 1; j <= d.nj; ++j){
        arq >> d.Q[j];
        //printf (" Q[%d] = %3.2f \n", j, d.Q[j]);        
    }    

    arq.close();
}
// ==============================
// iniciatilization
// ==============================
void iniciatilization(DAT &d, MP_CPX_DAT & mp){
    mp.ub = IloInfinity;  mp.old_lb = -IloInfinity;   mp.lb = 0;     mp.gap = 1;  iter = 0;  nobb = 0; TimeMasterInicial = 0;  TimeMaster = 0; TimeMasterTotal = 0;
}
// ==============================
// Function mp problem
// ==============================
void create_model_mp(DAT &d, MP_CPX_DAT &mp){
    IloEnv env = mp.env;
    mp.mod = IloModel(env); 
    mp.cplex = IloCplex(mp.mod);  
    mp.cplex.setWarning(env.getNullStream());
    mp.cplex.setOut(env.getNullStream());
    //mp.cplex.setParam(IloCplex::PreInd, false);       //presolve
    mp.cplex.setParam(IloCplex::Threads,1);
    mp.cplex.setParam(IloCplex::EpGap, 1.00e-08);       //mipgap
    mp.cplex.setParam(IloCplex::MIPDisplay, 2);         //mipdisplay

    //=========================
    //variables  
    //=========================   
    mp.eta = IloNumVar(env,0.0,+IloInfinity,ILOFLOAT);
    mp.z = IloNumVarArray(env,d.nk,0.0,1.0,ILOINT);
    mp.y = IloNumVarArray(env,d.nj,0.0,1.0,ILOINT);
    mp.v = IloNumVarArray(env, d.nij,0.0,+IloInfinity,ILOFLOAT);
    mp.x = IloNumVarArray(env,d.njk,0.0,+IloInfinity,ILOFLOAT);

    mp._z = IloNumArray(env,d.nk);
    mp._y = IloNumArray(env,d.nj);
    mp._zc = IloNumArray(env,d.nk);
    mp._yc = IloNumArray(env,d.nj);
    
    mp.constraintssystems4 = IloRangeArray(env);
    mp.cuts_benders = IloRangeArray(env);
    mp._rbs = IloNumArray(env);
    mp._lbs = IloNumArray(env);
    
    for(int i = 1; i <= d.ni; ++i){
        mp.maxD += d.dn[i] + d.dd[i];
    }
//===============
//obj. function- chinesempof
//===============
  char name[50];

    //minimize ofmp : sum{j in J} f1[j] * y[j] + sum{k in K} f2[k] * z[k] + eta;
    IloExpr xpfo(env);
    xpfo += mp.eta;
    for(int k = 1;  k <= d.nk; ++k){
        xpfo += d.f2[k] * mp.z[k-1];
    }
    for(int j = 1;  j <= d.nj; ++j){
        xpfo += d.f1[j] * mp.y[j-1];
    }
    mp.mpof = IloAdd(mp.mod, IloMinimize(env, xpfo));
    xpfo.end();     
    //===============
    // constraint
    //===============   
    //s.t. r1mp: sum{j in J} Q[j]*y[j] >= sum{i in I}(dn[i] + dd[i]);
    IloExpr r1mp(env);
    for(int j = 1; j <= d.nj; ++j){
        r1mp += d.Q[j]*mp.y[j-1];       
    }        
    r1mp -= mp.maxD;
    mp.mod.add(r1mp >= 0.0);
    r1mp.end(); 
            
    //s.t. r2mp: sum{k in K} B[k]*z[k] >= sum{i in I}(dn[i]+ dd[i]);
    IloExpr r2mp(env);
    for(int k = 1; k <= d.nk; ++k){
        r2mp += d.B[k]*mp.z[k-1];       
    }
    r2mp -= mp.maxD;
    mp.mod.add(r2mp >= 0.0);
    r2mp.end(); 
        
    //s.t. r3mp{l in L}: eta >= sum{i in I, j in J} (c1[i,j])*vl[l,i,j] + sum{j in J, k in K} (c2[j,k])*xl[l,j,k];
    IloExpr r3mp(env);
    r3mp += mp.eta;
    for (int i = 1; i <= d.ni; ++i){
        for (int j = 1; j <= d.nj; ++j){
           r3mp -= d.c1[i][j]*mp.v[d.nj*(i-1) + (j -1)];
        }
    }
    for (int j = 1; j <= d.nj; ++j){
        for (int k = 1; k <= d.nk; ++k){
           r3mp -= d.c2[j][k]*mp.x[d.nk*(j-1) + (k-1)];
        }
    }
    mp.mod.add(r3mp >= 0);
    r3mp.end();
    
    //r4mp{i in I,l in L}: -sum{j in J}  vl[l,i,j] <= - (dn[i] + _g[l,i] * dd[i]); #rhsd[h,j]
    for (int i = 1; i <= d.ni; ++i){
        IloExpr r4mp(env);
        for (int j = 1; j <= d.nj; ++j){
            r4mp -= mp.v[d.nj*(i-1) + (j -1)];
        }
        /*IloRange ctr;
        double rhs = -1.0*d.dn[i];
        ctr = (r4mp <= rhs);
        sprintf(name, "r4mp_%d", i-1);
        ctr.setName(name);
        
        mp.constraintssystems4.add(ctr);
        r4mp.end();*/
        
        double rhs = -1.0*d.dn[i];
        mp.constraintssystems4.add(r4mp <= rhs);
        r4mp.end();
        mp._lbs.add(-IloInfinity);
        mp._rbs.add(rhs);
    }
    mp.mod.add(mp.constraintssystems4); 
    
    //r5mp{j in J,l in L}: sum{k in K} xl[l,j,k] - sum{i in I} vl[l,i,j] >= 0;
    for (int j = 1; j <= d.nj; ++j){
        IloExpr r5mp(env);
        for (int k = 1; k <= d.nk; ++k){
            r5mp += mp.x[d.nk*(j-1) + (k-1)];
        }
        for (int i = 1; i <= d.ni; ++i){
            r5mp -= mp.v[d.nj*(i-1) + (j -1)];
        }
        mp.mod.add(r5mp >= 0);
        r5mp.end();
    }    
    //r6mp{k in K,l in L}: -sum{j in J} xl[l,j,k] >= -B[k] * z[k];
    for (int k = 1; k <= d.nk; ++k){
        IloExpr r6mp(env);
        for (int j = 1; j <= d.nj; ++j){
            r6mp -= mp.x[d.nk*(j-1) + (k-1)];
        }
        r6mp += d.B[k]*mp.z[k-1];   
        mp.mod.add(r6mp >= 0);
        r6mp.end();
    }    
    //r7mp{j in J,l in L}: -sum{k in K} xl[l,j,k] >= -Q[j] * y[j];
    for (int j = 1; j <= d.nj; ++j){
        IloExpr r7mp(env);
        for (int k = 1; k <= d.nk; ++k){
            r7mp -= mp.x[d.nk*(j-1) + (k-1)];
        }
        r7mp += d.Q[j]*mp.y[j-1];   
        mp.mod.add(r7mp >= 0);
        r7mp.end();
    }      
    //r8mp{j in J, k in K,l in L}:  -xl[l,j,k] >= -B[k] * y[j];
    for (int k = 1; k <= d.nk; ++k){   
        for(int j = 1; j <= d.nj; ++j){
            IloExpr r8mp(env);
            r8mp -= mp.x[d.nk*(j-1) + (k-1)];
            r8mp += d.B[k]*mp.y[j-1];   
            mp.mod.add(r8mp >= 0);
            r8mp.end();
        }
    }    
        
    mp.mod.add(mp.cuts_benders);
}

// ==============================
// cuts benders
// ==============================
void add_n_cuts_benders(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp){
    IloEnv env = mp.cplex.getEnv();
  
    // eta >= sum{i in I}(dn[i]*u[i] + dd[i]*w[i])
    //                 - sum{k in K}B[k]*_z[k]*alfa[k]
    //                 - sum{j in J}(Q[j]*_y[j])*gamma[j]
    //                 - sum{j in J,k in K} B[k]*_y[j]*lambda[j,k];
    IloExpr cut_benders(env);
    cut_benders += mp.eta;
    for(int i = 1; i <= d.ni; ++i){   
        cut_benders -= d.dn[i] * sp._u[i-1];
        cut_benders -= d.dd[i] * sp._w[i-1];
    }
    for(int k = 1; k <= d.nk; ++k){
        cut_benders += d.B[k] * mp.z[k-1] * sp._alfa[k-1];                               
    }
    for(int j = 1; j <= d.nj; ++j){
        cut_benders += d.Q[j] * mp.y[j-1] * sp._gamma[j-1];
        for(int k =1; k <= d.nk; ++k){
            cut_benders +=  d.B[k] * mp.y[j-1] * sp._lambda[(d.nj*(k-1)+j-1)];                           
        }
    }
    mp.cuts_benders.add(cut_benders >= 0);
    mp.mod.add(mp.cuts_benders);
    cut_benders.end();
} 
// ==============================
// Function spM problem
// ==============================
void create_model_spM(DAT &d, SP_CPX_DAT &spM){
    IloEnv env = spM.env;
    spM.mod = IloModel(env); 
    spM.cplex = IloCplex(spM.mod);
    spM.cplex.setWarning(env.getNullStream());
    spM.cplex.setOut(env.getNullStream());
    //spM.cplex.setParam(IloCplex::PreInd, false);       //presolve
    spM.cplex.setParam(IloCplex::Threads,1);
    spM.cplex.setParam(IloCplex::EpGap, 1.00e-08);       //mipgap
    spM.cplex.setParam(IloCplex::MIPDisplay, 2);         //mipdispMlay
    spM.cplex.setParam(IloCplex::NumericalEmphasis,1);   //NumericalEmphasis
    spM.cplex.setParam(IloCplex::EpMrk, 0.01);           // tolerance makowitz
    //=========================
    //variables  
    //=========================  
    spM.u = IloNumVarArray(env,d.ni,0.0,+IloInfinity,ILOFLOAT); 
    spM.pi = IloNumVarArray(env,d.nj,0.0,+IloInfinity,ILOFLOAT);
    spM.alfa = IloNumVarArray(env,d.nk,0.0,+IloInfinity,ILOFLOAT);
    spM.gamma = IloNumVarArray(env,d.nj,0.0,+IloInfinity,ILOFLOAT); 
    spM.lambda = IloNumVarArray(env,d.njk,0.0,+IloInfinity,ILOFLOAT);
    spM._coef_alfa = IloNumArray(env,d.nk);
    spM._coef_gamma = IloNumArray(env,d.nj);
    spM._coef_lambda = IloNumArray(env,d.njk);
    spM.BigM = IloNumArray(env,d.ni);

    //===============
    //obj. function- spMof
    //===============
    //maximize ofspMl: sum{i in I}(dn[i] + dd[i])*u[i])
    //                 - sum{k in K}B[k]*_z[k]*alfa[k]
    //                 - sum{j in J}(Q[j]*_y[j])*gamma[j]
    //                 - sum{j in J,k in K} B[k]*_y[j]*lambda[j,k];
    IloExpr xpfo(env);
    for(int i = 1; i <= d.ni; ++i){   
        xpfo += (d.dn[i]+ d.dd[i])*spM.u[i-1];
        
    }
    for(int k = 1; k <= d.nk; ++k){
        xpfo -= spM.alfa[k-1];                               
    }
    for(int j = 1; j <= d.nj; ++j){
        xpfo -= spM.gamma[j-1];
        for(int k =1; k <= d.nk; ++k){
            xpfo -= spM.lambda[(d.nj*(k-1)+j-1)];                           
        }
    }

    spM.spMof = IloAdd(spM.mod, IloMaximize(env, xpfo));
    xpfo.end();  
    //===============
    //restriction
    //===============   
    //r1spl{i in I, j in J}: u[i] - pi[j] <= c1[i,j];
    for(int i = 1; i <= d.ni; ++i){                    
        for(int j = 1; j <= d.nj; ++j){
            IloExpr spr1(env);  
            spr1 += spM.u[i-1];
            spr1 -= spM.pi[j-1];
            spr1 -= d.c1[i][j];
            spM.mod.add(spr1 <= 0.0);
            spr1.end();            
        }
    } 
    //r2spl{ j in J, k in K}: pi[j] - alfa[k] - gamma[j] - lambda[j,k] <= c2[j,k];
    for(int k = 1; k <= d.nk; ++k){                    
        for(int j = 1; j <= d.nj; ++j){
            IloExpr spr2(env);  
            spr2 += spM.pi[j-1];
            spr2 -= spM.alfa[k-1];
            spr2 -= spM.gamma[j-1];
            spr2 -= spM.lambda[d.nj*(k-1)+j-1];
            spr2 -= d.c2[j][k];
            spM.mod.add(spr2 <= 0.0);
            spr2.end();            
        }
    }
    
}

// ==============================
// Function sp problem
// ==============================
void create_model_sp(DAT &d, SP_CPX_DAT &sp){
    IloEnv env = sp.env;
    sp.mod = IloModel(env); 
    sp.cplex = IloCplex(sp.mod);
    sp.cplex.setWarning(env.getNullStream());
    sp.cplex.setOut(env.getNullStream());
    //sp.cplex.setParam(IloCplex::PreInd, false);       //presolve
    sp.cplex.setParam(IloCplex::Threads,1);
    sp.cplex.setParam(IloCplex::EpGap, 1.00e-08);       //mipgap
    sp.cplex.setParam(IloCplex::MIPDisplay, 2);         //mipdisplay
    sp.cplex.setParam(IloCplex::NumericalEmphasis,1);   //NumericalEmphasis
    sp.cplex.setParam(IloCplex::EpMrk, 0.01); 
    //=========================
    //variables  
    //=========================  
    sp.g = IloNumVarArray(env,d.ni,0.0,1.0,ILOINT);
    sp.u = IloNumVarArray(env,d.ni,0.0,+IloInfinity,ILOFLOAT); 
    sp.w = IloNumVarArray(env,d.ni,0.0,+IloInfinity,ILOFLOAT);
    sp.pi = IloNumVarArray(env,d.nj,0.0,+IloInfinity,ILOFLOAT);
    
    sp.alfa = IloNumVarArray(env,d.nk,0.0,+IloInfinity,ILOFLOAT);
    sp.gamma = IloNumVarArray(env,d.nj,0.0,+IloInfinity,ILOFLOAT); 
    sp.lambda = IloNumVarArray(env,d.njk,0.0,+IloInfinity,ILOFLOAT);
    sp._u = IloNumArray(env,d.ni); 
    sp._w = IloNumArray(env,d.ni);
    sp._alfa = IloNumArray(env,d.nk);
    sp._gamma = IloNumArray(env,d.nj); 
    sp._lambda = IloNumArray(env,d.njk);
    sp._g = IloNumArray(env,d.ni);
    //sp.BigM = IloNumArray(env,d.ni);
    //sp._coef_alfa = IloNumArray(env,d.nk);
    //sp._coef_gamma = IloNumArray(env,d.nj);
    //sp._coef_lambda = IloNumArray(env,d.njk);
    sp.constraintsBigM1 = IloRangeArray(env); 
    
    //double Maux, M = 0;
    /*for( i = 1; i <= d.ni; ++i){
        M = 0;
        for( j = 1; j<= d.nj; ++j){
            for( k = 1; k <= d.nk; ++k){
                Maux = d.c1[i][j] + d.c2[j][k];
                //printf (" Maux = %3.2f ", Maux);
                    //printf("\n *** erro spe ***\n");

                if(Maux >= M){
                    M = Maux;
                } 
            }
        }
        sp.BigM[i-1] = M;
        //printf ("\n sp.BigM[i]   = %3.2f \n\n", sp.BigM[i]);
    }*/
    //===============
    //obj. function- spof
    //===============
    //maximize ofspl: sum{i in I}(dn[i]*u[i] + dd[i]*w[i])
    //                 - sum{k in K}B[k]*_z[k]*alfa[k]
    //                 - sum{j in J}(Q[j]*_y[j])*gamma[j]
    //                 - sum{j in J,k in K} B[k]*_y[j]*lambda[j,k];
    IloExpr xpfo(env);
    for(int i = 1; i <= d.ni; ++i){   
        xpfo += d.dn[i]*sp.u[i-1];
        xpfo += d.dd[i]*sp.w[i-1];
    }
    for(int k = 1; k <= d.nk; ++k){
        xpfo -= sp.alfa[k-1];                               
    }
    for(int j = 1; j <= d.nj; ++j){
        xpfo -= sp.gamma[j-1];
        for(int k =1; k <= d.nk; ++k){
            xpfo -= sp.lambda[(d.nj*(k-1)+j-1)];                           
        }
    }

    sp.spof = IloAdd(sp.mod, IloMaximize(env, xpfo));
    xpfo.end();  
    //===============
    //restriction
    //===============   
    //r1spl{i in I, j in J}: u[i] - pi[j] <= c1[i,j];
    for(int i = 1; i <= d.ni; ++i){                    
        for(int j = 1; j <= d.nj; ++j){
            IloExpr spr1(env);  
            spr1 += sp.u[i-1];
            spr1 -= sp.pi[j-1];
            spr1 -= d.c1[i][j];
            sp.mod.add(spr1 <= 0.0);
            spr1.end();            
        }
    } 
    //r2spl{ j in J, k in K}: pi[j] - alfa[k] - gamma[j] - lambda[j,k] <= c2[j,k];
    for(int k = 1; k <= d.nk; ++k){                    
        for(int j = 1; j <= d.nj; ++j){
            IloExpr spr2(env);  
            spr2 += sp.pi[j-1];
            spr2 -= sp.alfa[k-1];
            spr2 -= sp.gamma[j-1];
            spr2 -= sp.lambda[d.nj*(k-1)+j-1];
            spr2 -= d.c2[j][k];
            sp.mod.add(spr2 <= 0.0);
            spr2.end();            
        }
    }
    //r3spl: sum{i in I}g[i] <= GAMMA;
    IloExpr spr3(env);
    for(int i = 1; i <= d.ni; ++i){
        spr3 += sp.g[i-1];
    }
    sp.mod.add(spr3 <= d.Gamma);
    spr3.end();
    //r4spl{i in I}: w[i] <= u[i];
    for(int i = 1; i <= d.ni; ++i){
        IloExpr spr4(env);
        spr4 += sp.w[i-1];
        spr4 -= sp.u[i-1];
        sp.mod.add(spr4 <= 0.0);
        spr4.end();                                   
    }
    //r5spl{i in I}: w[i] <= BigM[i]*g[i]; 
    for(int i = 1; i <= d.ni; ++i){
        IloExpr spr5(env);
        spr5 += sp.w[i-1];
        spr5 += (-1.0)*sp.g[i-1]; //sp.BigM[i-1]* sp.g[i-1]
        sp.constraintsBigM1.add(spr5 <= 0.0);
        spr5.end();                                   
    }
    sp.mod.add(sp.constraintsBigM1);
    /*
    //s.t. r6spl{i in I}: -w[i] <= -u[i] + BigM[i]*(1-g[i]);
    for(int i = 1; i <= d.ni; ++i){
        IloExpr spr6(env);
        spr6 -= sp.w[i-1];
        spr6 += sp.u[i-1];
        spr6 -= sp.BigM[i-1]; 
        spr6 += sp.BigM[i-1]*sp.g[i-1];

        sp.constraintsBigM2.add(spr6 <= 0.0);
        spr6.end();                                   
    }
    */
    //sp.mod.add(sp.constraintsBigM2);
}

// ==============================
//  function solver mp 
// ==============================
 void solve_mp(DAT &d, MP_CPX_DAT &mp){
    mp.cplex.solve();             
    mp.lb = (double) mp.cplex.getObjValue();
   
    mp.cplex.getValues(mp._y,mp.y);
    mp.cplex.getValues(mp._z,mp.z);   
}
// ==============================
//  function solver spM
// ==============================
void solve_spM(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &spM){
    for(int k = 1; k <= d.nk; ++k ){                     
        spM._coef_alfa[k-1] =  -1.0*d.B[k]*mp._z[k-1];
    } 
    for(int j = 1; j <= d.nj; ++j ){                     
        spM._coef_gamma[j-1] =  -1.0*d.Q[j]*mp._y[j-1];
        for(int k = 1; k <= d.nk; ++k ){                     
            spM._coef_lambda[d.nj*(k-1) + j-1] =  -1.0*d.B[k]*mp._y[j-1];
        }
    }
    spM.spMof.setLinearCoefs(spM.alfa, spM._coef_alfa);  
    spM.spMof.setLinearCoefs(spM.gamma, spM._coef_gamma);  
    spM.spMof.setLinearCoefs(spM.lambda, spM._coef_lambda);    
    spM.cplex.solve();
    if (spM.cplex.getStatus() != IloAlgorithm::Optimal){
        cout << "Subproblem  spM:: " << spM.cplex.getStatus() << endl;
        exit(1);
    }
    spM.cplex.getValues(spM.BigM, spM.u);
    
    
}
// ==============================
//  function solver sp
// ==============================
void solve_sp(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp, SP_CPX_DAT &spM){
    /*for( k = 1; k <= d.nk; ++k ){                     
        sp._coef_alfa[k-1] =  -1.0*d.B[k]*mp._z[k-1];
    } 
    for(int j = 1; j <= d.nj; ++j ){                     
        sp._coef_gamma[j-1] =  -1.0*d.Q[j]*mp._y[j-1];
        for(int k = 1; k <= d.nk; ++k ){                     
            sp._coef_lambda[d.nj*(k-1) + j-1] =  -1.0*d.B[k]*mp._y[j-1];
        }
    }*/
    sp.spof.setLinearCoefs(sp.alfa, spM._coef_alfa);  
    sp.spof.setLinearCoefs(sp.gamma, spM._coef_gamma);  
    sp.spof.setLinearCoefs(sp.lambda, spM._coef_lambda);  
    for(int i = 1; i <= d.ni; ++i){
        sp.constraintsBigM1[i-1].setLinearCoef(sp.g[i-1], -1.0*spM.BigM[i-1]);
    }
    
    sp.cplex.solve();
    if (sp.cplex.getStatus() != IloAlgorithm::Optimal){
        cout << "Subproblem sp :: " << sp.cplex.getStatus() << endl;
        exit(1);
    }
    else{
        sp.cplex.getValues(sp._u,sp.u);
        sp.cplex.getValues(sp._w,sp.w);
        sp.cplex.getValues(sp._alfa,sp.alfa);
        sp.cplex.getValues(sp._gamma,sp.gamma);
        sp.cplex.getValues(sp._lambda,sp.lambda);
        sp.cplex.getValues(sp._g,sp.g); 
        // ==============
        // for ub
        // ==============
        mp.sup = (double) sp.cplex.getObjValue();
        for (int j = 1; j <= d.nj; ++j){
            mp.sup += d.f1[j] * mp._y[j-1];
        }
        for (int k = 1; k <= d.nk; ++k){
            mp.sup += d.f2[k] * mp._z[k-1];  
        }
    }
}
// ==============================
//  function solver spM papadakos
// ==============================
void solve_spMpapadakos(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &spM){
    for(int k = 1; k <= d.nk; ++k ){                     
        spM._coef_alfa[k-1] =  -1.0*d.B[k]*mp._zc[k-1];
    } 
    for(int j = 1; j <= d.nj; ++j ){                     
        spM._coef_gamma[j-1] =  -1.0*d.Q[j]*mp._yc[j-1];
        for(int k = 1; k <= d.nk; ++k ){                     
            spM._coef_lambda[d.nj*(k-1) + j-1] =  -1.0*d.B[k]*mp._yc[j-1];
        }
    }
    spM.spMof.setLinearCoefs(spM.alfa, spM._coef_alfa);  
    spM.spMof.setLinearCoefs(spM.gamma, spM._coef_gamma);  
    spM.spMof.setLinearCoefs(spM.lambda, spM._coef_lambda);    
    spM.cplex.solve();
    if (spM.cplex.getStatus() != IloAlgorithm::Optimal){
        cout << "Subproblem  spMpapadakos:: " << spM.cplex.getStatus() << endl;
        exit(1);
    }
    spM.cplex.getValues(spM.BigM, spM.u);   
}
// ==============================
//  function solver papadakos
// ==============================
void solve_papadakos(DAT &d, MP_CPX_DAT &mp, SP_CPX_DAT &sp, SP_CPX_DAT &spM){
    //register int i,k,j;
    /*for(int k = 1; k <= d.nk; ++k ){                     
        sp._coef_alfa[k-1] =  -1.0*d.B[k]*mp._zc[k-1];
    } 
    for(int j = 1; j <= d.nj; ++j ){                     
        sp._coef_gamma[j-1] =  -1.0*d.Q[j]*mp._yc[j-1];
        for(int k = 1; k <= d.nk; ++k ){                     
            sp._coef_lambda[d.nj*(k-1) + j-1] =  -1.0*d.B[k]*mp._yc[j-1];
        }
    }*/
    sp.spof.setLinearCoefs(sp.alfa, spM._coef_alfa);  
    sp.spof.setLinearCoefs(sp.gamma, spM._coef_gamma);  
    sp.spof.setLinearCoefs(sp.lambda, spM._coef_lambda);  
    for(int i = 1; i <= d.ni; ++i){
        sp.constraintsBigM1[i-1].setLinearCoef(sp.g[i-1], (-1.0)*spM.BigM[i-1]);
    }
    
    sp.cplex.solve();
    if (sp.cplex.getStatus() != IloAlgorithm::Optimal){
        cout << "Subproblem  papadakos:: " << sp.cplex.getStatus() << endl;
        exit(1);
    }
    else{
        sp.cplex.getValues(sp._u,sp.u);
        sp.cplex.getValues(sp._w,sp.w);
        sp.cplex.getValues(sp._alfa,sp.alfa);
        sp.cplex.getValues(sp._gamma,sp.gamma);
        sp.cplex.getValues(sp._lambda,sp.lambda);
        sp.cplex.getValues(sp._g,sp.g); 
    }
}
// ==============================
//  solution
// ==============================
void Print_solution(DAT &d,MP_CPX_DAT &mp, SP_CPX_DAT &sp){
        double TempoporsegMaster = TimeMasterTotal/iter;
        int ni = d.ni;
        int gam = 100*d.Gamma/ni;
        //===========              
        // solution 
        //===========   
        FILE *arquivo2;
        arquivo2=fopen("05-testes51-bcg-gfixo-result-tabelar-2stge-ro-cflp.txt","aw+");
        if(arquivo2 == NULL){
            printf("Não foi possivel abrir o arquivo2");
            exit(0);
        }
        fprintf (arquivo2,"bcg,  nk = %3d, nj = %3d, ni = %3d, Gamma = %3d || %2s | %6.0f |%5.0f | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f\n",d.nk, d.nj, d.ni , gam, d.name, iter , nobb, mp.lb, mp.ub, 100*mp.gap, TimeMasterTotal, TempoporsegMaster, totalTime);
        fclose(arquivo2);
}

