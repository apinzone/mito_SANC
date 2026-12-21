#include "subcell.hpp"
#include "ExplicitSolver.hpp"


#ifdef ___DEBUG
#include <iomanip>
#endif

//cell parameters
const double CSubcell::vjsr = 0.02 * 0.5/**0.5*0.5*/; // [um^3]  // 19:43:48, Thu, 13-December-2018, By Haibo times 0.5
//const double CSubcell::vp_ave = 0.00126; //test Song  scaling
const double CSubcell::vp_ave = 0.00126 * 2; // because the ratio between vp and vi is smaller than the shannon model (increased two fold here); // [um^3]
// const double CSubcell::Cmem = 1.1 * (1e-10); //  [F] *) xw: add Cm from GB model to convert the current and deliver tp "cell.cc"
const double CSubcell::Cmem = 0.25 * (1e-10); //  Haibo modified to 25 pF for SAN of mouse
// const double CSubcell::Cmem=3.1*(1e-10); //  [F]  *) xw: get this from Icabk equation


inline unsigned int xorshift(unsigned int *xx, unsigned int *yy, unsigned int *zz, unsigned int *ww)
{
  unsigned int t = (*xx ^ (*xx << 11)); *xx = *yy; *yy = *zz; *zz = *ww;
  return ( *ww = (*ww ^ (*ww >> 19)) ^ (t ^ (t >> 8)) );
}


CSubcell::CSubcell(int sizex, int sizey, int sizez, int fmesh, double xii)
{
  if (fmesh == 1)
    dt = 0.1;
  else if (fmesh == 5)
    dt = 0.005;
  else if (fmesh == 3)
    dt = 0.01;
  else {
    cerr << "fine mesh incorrect !\n";
    exit(1);
  }


  ncx_scale = 1.0;

  nx = sizex;
  ny = sizey;
  nz = sizez;


  NUM_Ttubule = nx * ny * nz;
  finemesh = fmesh;
  xi = xii;
  n = nn = 0;
  layer = 2; // *) xw: the default # layer

  //Mito indexing 

  //parameters
  cao = 1.8; // [mM]
  nao = 136.0;  // [mM]
  vup = 0.3; //[uM/ms]  // original
  vup = 0.3 * 4; //[uM/ms] // 16:25:22, Tue, 13-August-2019, By Haibo
  vup = 0.3 * 4; //[uM/ms] // 17:35:32, Thu, 09-January-2020, By Haibo
  //ATP Dependent SERCA Pars // 25-September-2026, By Anthony
  kmupATP = 10.0 ; 
  kiup = 140 ;
  kiupprime = 5100 ; 
  // vnaca=21.0;  //*) xw : [uM/ms];When using the Cmem as 310pF, vnaca shoule be 21.0[uM/ms] or 3.155 [A/F]; after using 110pF, it should be 7.452 [uM/ms]
  // vnaca = 7.452 * 4;
  // vnaca=21.0*0.7;  // *) xw: change the maxium NCX flux according to the Atrium -70% INCX;
  // vnaca=1.05*0.7; // *) xw: change the maxium NCX flux according to the Atrium -70% INCX; Then the paper indicate this value should be 1.05,  but it's a typo
#ifdef ___USE_ORG_PARAM
  Jmax = 0.0147;
  Ku = 3.8 * 0.0001;
  Kb = 5 * 0.00001;
  tauu = 125.00;
  taub = 5.0;
  tauc1 = 1.0;
  tauc2 = 1.0;
  hh = 23;
  KK = 850;
  gcabk = 0;
  qslcap = 0;
#else
  Jmax = 0.0147 * 18;
  Ku = 5.0;
  Kb = 0.005;
  tauu = 1250.0;
  taub = 0.5;
  tauc1 = 2.0;
  tauc2 = 0.3;
  hh = 10;
  KK = 1400;
  gcabk = 0.0002513 * 20;
  qslcap = 2.35 * 4;
#endif

  MaxSR = 15;
  MinSR = 1;
  ec50SR = 450;
  hkosrca = 2.5;



  kup = 0.123;
  // kup = 0.123*1.5; // 17:35:03, Thu, 09-January-2020, By Haibo
  KNSR = 1700;

  gca = 1.0;
  // gca=0;
  NoCaL = 4;

  gleak = 1.035 * 0.00001;


  taup = 0.022;
  BCSQN = 400;

  tautr = 5.0;
  // tautr = 40.0;  // 40 from Maltsev and Lakatta 2009

  Kc = 600.0;
  nM = 15;
  nD = 35;
  rhoinf = 5000;

  BCSQN0 = 400;

  //#ifdef ___SIGMOID
  Kcp = 100;
  pedk12 = 0.000001;
  pedk43 = 0.000001;
  //#endif

  seed = 0;
  initialized = false;
  bc = 0;
// #ifdef ___NCX
  // NCXalpha = 0.11;
  NCXalpha = 0.5;
  NCX_gamma = 0.0;

  if (NCXalpha + NCX_gamma > 1) {
    std::cerr << "NCXalpha + NCX_gamma > 1; NCX_gamma = " << NCX_gamma << std::endl;
    std::exit(0);
  }
  // NCXalpha = 0.8;

  BkCa_alpha = 1 * 0.11;
  Cap_alpha = 1 * 0.11;

  // CaT distribution
  // alpha -cleft; beta (SL) = 1 - alpha - gamma; gamma - cytosol
  alpha_CaT = 1 * 0.5;
  gamma_CaT = 0.0;

  if (alpha_CaT + gamma_CaT > 1) {
    std::cerr << "alpha_CaT + gamma_CaT > 1; gamma_CaT = " << gamma_CaT << std::endl;
    std::exit(0);
  }

  // NCXalpha = 1;
// #endif
#ifdef ___DEBUG
  bSTOP = false;
#endif

#ifdef __EGTA_
  BEGTA = 350.0;
#endif

  ica_stan = 0.0;
  incx_stan = 0.0;
  icabk_stan = 0.0;
  ipca_stan = 0.0;

  svr = 1.0;//  // 11:08:06, Fri, 07-December-2018, By Haibo 1.0 / 3.5;

#ifndef __UNIFORM_TUBULE
  hp_ryr = 1.0;
#endif


  num_open_ICaL = 0;
}



void CSubcell::init(double initci, double initcj, int LTCC_alpha_in, int LTCC_gamma_in, int rand_seed)
{
  nxny = nx * ny;
  n = nx * ny * nz;

  finemesh3 = finemesh * finemesh * finemesh;
  nnx = finemesh * nx;
  nny = finemesh * ny;
  nnz = finemesh * nz;
  nnxnny = nnx * nny;
  nn = nnx * nny * nnz;

  //Mito Grid Dimensions
  nx_mito = nx / nxover_nxmito ;
  ny_mito = ny / nyover_nymito ; 
  nz_mito = nz / nzover_nzmito ; 
  n_mito = nx_mito * ny_mito * nz_mito; 
  //std::cout << nx_mito << "," << ny_mito << "," << nz_mito << "," << n_mito << "\n"; 

  //cell parameters
  vi =  1.5 * 0.5 / finemesh3;
  vs = 0.025 / finemesh3;
  vnsr = 0.025 / finemesh3;
  nCRU_per_mito = nxover_nxmito * nyover_nymito * nzover_nzmito ; 
  V_mito = nCRU_per_mito * vi * (3.3 / 5.0) ;
  mito.V_mito_over_V_cyto = V_mito / vi ;
  mito.V_mito_over_V_cyto_redox = V_mito / vi ;

  tausT = /*0.2**/xi * 1.42 / (finemesh * finemesh);
  // tausL = xi * 3.4 / (finemesh * finemesh);
  tausL = /*0.2**/xi * 1.42 / (finemesh * finemesh);  // 17:14:34, Sun, 03-May-2020, By Haibo; this would accerate rate
  taumninv = 2 / tausL + 4 / tausT;


  tauiT = xi * 2.93 / (finemesh * finemesh);
  tauiL = xi * 2.32 / (finemesh * finemesh);
  taunsrT = xi * 7.2 / (finemesh * finemesh);
  taunsrL = xi * 24.0 / (finemesh * finemesh);


  // *)xw:test value
  // tauiT=xi*0.6/(finemesh*finemesh);
  // tauiL=xi*0.6/(finemesh*finemesh);
  // taunsrT=xi*15.0/(finemesh*finemesh);
  // taunsrL=xi*15.0/(finemesh*finemesh);
  // %%%%%%%%%%%%%%%%%%%%%

  tausi = 0.1 / (finemesh * finemesh);

  ci            = new double [nn];
  cs            = new double [nn];
  cp            = new double [n];
  cjsr          = new double [n];
  cnsr          = new double [nn];
  cati          = new double [nn];

  Tropc_vec     = new double [nn];
  CaM_vec       = new double [nn];
  Myosin_Ca_vec = new double [nn];
  Myosin_Mg_vec = new double [nn];
  SRB_vec       = new double [nn];

  impair_status_map = new int [n] ; 
  mito_Jflux_cp = new double [n] ;
  mito_Jflux_cs = new double [n] ;
  mito_Jflux_ci = new double [n] ; 
  mito_NCXflux_ci = new double [n] ;

  //allocate memory for mito states 
  mcu_cleft_frac = new double[n_mito] ;
  mcu_subsl_frac = new double[n_mito] ;
  psi_mito = new double[n_mito] ;
  ca_mito  = new double[n_mito] ;
  Pi_mito = new double[n_mito] ;
  H_mito = new double[n_mito] ;
  ADP_mito = new double[n_mito] ;
  NADH_mito = new double[n_mito] ;
  ISO = new double[n_mito] ;
  AKG = new double[n_mito] ;
  SCOA = new double[n_mito] ;
  SUCC = new double[n_mito] ;
  FUM = new double[n_mito] ;
  MAL = new double[n_mito] ;
  OAA = new double[n_mito] ;
  NADPH_mito = new double[n_mito] ;
  SO2_mito = new double[n_mito] ;
  H2O2_mito = new double[n_mito] ;
  GSH_mito = new double[n_mito] ;
  GSSG_mito = new double[n_mito] ;
  TRXSH2_mito = new double[n_mito] ;
  PSSG_mito = new double[n_mito] ;
  mito_f = new Mito::MitoFluxes[n_mito] ; 
  cyto_f = new Mito::MitoFluxes[n] ; 

  //Allocate memory for cyto redox/metabolic states
  ATP_cyto = new double[n] ; 
  ADP_cyto = new double [n] ;
  J_ATP_D = new double [n] ;
  ATP_prod_rate = new double [n] ; 
  SO2_cyto = new double [n] ;
  H2O2_cyto = new double [n] ;
  GSH_cyto = new double [n] ;
  TRXSH2_cyto = new double [n] ;
  PSSG_cyto = new double [n] ;
  J_H2O2_D = new double [n] ; 
  GSSG_cyto = new double [n] ; 

  for (int id = 0; id < nn; ++id)
  {
    Tropc_vec[id]     = 8.773191e-3;  //  // unit of buffers: mM
    CaM_vec[id]       = 2.911916e-4;  //  // unit of buffers: mM
    Myosin_Ca_vec[id] = 1.298754e-3;  //  // unit of buffers: mM
    Myosin_Mg_vec[id] = 1.381982e-1;  //  // unit of buffers: mM
    SRB_vec[id]       = 2.143165e-3;  //  // unit of buffers: mM
  }

  //Mito state variable initialization, vector of ICs acquired from ICs directory depending on simulation conditions. 
  //std::map<std::string,double> mito_ic = read_ICs("ICs/ic_km4_nhe10_9p4Hz.csv"); //put path to desired IC file for metabolic and redox here, Original 2D-derived ICs
  std::map<std::string,double> mito_ic = read_ICs("ICs/ic_final_flux_split") ; 
  for (int id = 0; id < n_mito; ++id)

  {
    ca_mito[id] = mito_ic.at("ca_mito") ; //mM
    ADP_mito[id] = mito_ic.at("ADP_mito") ; //mM
    psi_mito[id] = mito_ic.at("psi_mito") ; // mV
    NADH_mito[id] = mito_ic.at("NADH_mito") ; // mM
    H_mito[id] = mito_ic.at("H_mito") ; //mM
    Pi_mito[id] = mito_ic.at("Pi_mito") ; //mM
    ISO[id] = mito_ic.at("ISO") ; //mM
    AKG[id] = mito_ic.at("AKG") ; //mM
    SCOA[id] = mito_ic.at("SCOA") ; //mM
    SUCC[id] = mito_ic.at("SUCC") ; //mM
    FUM[id] = mito_ic.at("FUM") ; //mM
    MAL[id] = mito_ic.at("MAL") ; //mM
    OAA[id] = mito_ic.at("OAA") ; //mM
    NADPH_mito[id] = mito_ic.at("NADPH_mito") ; //mM
    SO2_mito[id] = mito_ic.at("SO2_mito") ; //mM
    H2O2_mito[id] = mito_ic.at("H2O2_mito") ; //mM
    GSH_mito[id] = mito_ic.at("GSH_mito") ; //mM
    GSSG_mito[id] = mito_ic.at("GSSG_mito") ; //mM
    TRXSH2_mito[id] = mito_ic.at("TRXSH2_mito") ; //mM
    PSSG_mito[id] = mito_ic.at("PSSG_mito") ; //mM
  }
  //  cats=new double [nn];

  //Cyto state variable for metabolic / redox initialization 
   for (int i = 0; i < n; ++i)
  {
    ADP_cyto[i] = mito_ic.at("ADP_cyto") * 1e3 ; //mm -> uM
    ATP_cyto[i] = (mito.TAN_cyto - mito_ic.at("ADP_cyto")) * 1e3;  // mM -> uM
    SO2_cyto[i] = mito_ic.at("SO2_cyto") ; //mM
    H2O2_cyto[i] = mito_ic.at("H2O2_cyto") ; //mM
    GSH_cyto[i] = mito_ic.at("GSH_cyto") ; //mM
    GSSG_cyto[i] =  mito_ic.at("GSSG_cyto") ;  //mM
    TRXSH2_cyto[i] = mito_ic.at("TRXSH2_cyto") ; //mM
    PSSG_cyto[i] = mito_ic.at("PSSG_cyto") ; //mM
  }
 
  avg_ADP = mito_ic.at("ADP_cyto") * 1e3;
  avg_ATP = (mito.TAN_cyto - mito_ic.at("ADP_cyto")) * 1e3;

#ifdef ___DETERMINISTIC
  c1 = new double [n];
  c2 = new double [n];
  i1ca = new double [n];
  i1ba = new double [n];
  i2ca = new double [n];
  i2ba = new double [n];

  fryr1 = new double [n];
  fryr2 = new double [n];
  fryr3 = new double [n];
#else
  y = new int [n * NoCaL];
  ryr1 = new int [n];
  ryr2 = new int [n];
  ryr3 = new int [n];
  nryr = new int [n];
#endif

  tubule_flag = new double [n];

  CRU_type = new int [n];
  CRU_mito_assignment = new int [n] ;
  CRU_producer_status = new int [n_mito] ; 
  ATP_impair = new bool [n_mito] ;

  set_lateral_Ttubule();
  n_tubule = 0; 
  for (int i = 0; i < n; ++i)
    if (tubule_flag[i] == 1.0) n_tubule++;

  if (n_tubule == 0) {
    std::cerr << "n_tubule == 0; Na/K ATP distribution would divide by zero" << std::endl;
    std::exit(1);
}
  // 18:15:28, Tue, 11-December-2018, By Haibo


  LTCC_alpha = LTCC_alpha_in;
  LTCC_gamma = LTCC_gamma_in;

  LTCC_beta = 8 - (LTCC_alpha + LTCC_gamma);  // NUM of LTCC in SL region

  if (LTCC_alpha + LTCC_gamma > 8 or LTCC_alpha + LTCC_gamma < 0) {
    std::cerr << "LTCC_alpha + LTCC_gamma > 8; LTCC_gamma = " << LTCC_gamma << std::endl;
    std::cerr << "or LTCC_alpha + LTCC_gamma < 0; LTCC_gamma = " << LTCC_gamma << std::endl;
    std::exit(0);
  }


  // debug here.
  // for comparison, each space should have 8 LTCCs to ensure the random numbers are identical (strictly)
  // and need to scale the current of each compartment accordingly, for example, evenly (1/3) split among the 3 spaces
  /*LTCC_alpha = 8;
  LTCC_beta = 8;
  LTCC_gamma = 8;*/
  /*LTCC_alpha = 0;
  LTCC_beta = 4;
  LTCC_gamma = 0;*/

  for (int i = 0; i < n; ++i)
  {
    if (LTCC_alpha > 0)
      ical13_vec.push_back(ical13(LTCC_alpha, i, rand_seed)); // default, seed = 0;
    if (LTCC_beta > 0)
      ical13_vec_sl.push_back(ical13(LTCC_beta, i, rand_seed)); // default, seed = 0;
    if (LTCC_gamma > 0)
      ical13_vec_ci.push_back(ical13(LTCC_gamma, i, rand_seed)); // default, seed = 0;
    // random_num.push_back(xor_rand(0, i));

    if (tubule_flag[i] == 1.0)
      RyR_vec.push_back(RyR(100, i, rand_seed));
    else
      RyR_vec.push_back(RyR(1, i, rand_seed));
  }

  // *) xw: output currents matrix
  j_serca = new double [nn];
  j_ryr = new double [n];

  ica_array = new double [n];
  ica_array_sl = new double [n];
  ica_array_ci = new double [n];


  for (int i = 0; i < n; ++i)
  {
    ica_array[i] = 0;
    ica_array_sl[i] = 0;
    ica_array_ci[i] = 0;
  }
  ncx_array = new double [nn];

  for (int i = 0; i < nn; ++i)
  {
    ncx_array[i] = 0;
  }



  icabk_array = new double [nn];
  jpca_array = new double [nn];

  vp = new double [n];
  // tubule_flag=new double [n];

  Jmaxx = new double [n];
  cscp1 = new double [nn];
  cscp2 = new double [nn];

  Ici = new double [nn];
  Icnsr = new double [nn];
#ifndef __RYR_UNIFORM
  sigma = new double [n];
#endif

#ifdef ___NO_CS_BUFFER
  csmn = new double [nn];
#else
  Ics = new double [nn];
  Idps = new double [nn];
#endif

#ifdef ___EGTA
  caEGTAi = new double [nn];
  caEGTAs = new double [nn];
#endif
  // *) xw: add the output of sacrolemmal area NCX flux
#ifdef ___NCX
  ncx_array_sl = new double [n];

  for (int i = 0; i < n; ++i)
  {
    ncx_array_sl[i] = 0;
  }
#endif

  Itr = new double [nn];

  crupos = new int [n];

  //random number
  xsx = new unsigned int [n];
  xsy = new unsigned int [n];
  xsz = new unsigned int [n];
  xsw = new unsigned int [n];
#pragma ivdep
#pragma vector always
  for (int id = 0; id < n; id++)
  {
    xsx[id] = 123456789 + id + seed;
    xsy[id] = 362436069 + id * 100 + seed * 10;
    xsz[id] = 521288629 + id * 1000 + seed * 100;
    xsw[id] = 88675123 + id * 10000 + seed * 1000;
    for (int i = 0; i < 1000; i++)
      xorshift(&xsx[id], &xsy[id], &xsz[id], &xsw[id]);
  }

//initial conditions
for (int id = 0; id < n; ++id) {
  impair_status_map[id] = 0;
}
#pragma ivdep
#pragma vector always
  for (int id = 0; id < nn; id++)
  {
    ci[id] = initci;
    cs[id] = initci;
    cnsr[id] = initcj;
    Icnsr[id] = 0;

#ifdef ___NO_CS_BUFFER
    csmn[id] = 0;
#else
    Ics[id] = 0;
    Idps[id] = 0;
#endif
    // *) xw: j_serca
    j_serca[id] = 0;

    Ici[id] = 0;

    cscp1[id] = 0;
    cscp2[id] = 0;
    Itr[id] = 0;
  }
  resetBuffer();
#pragma ivdep
#pragma vector always
  for (int id = 0; id < n; id++)
  {
    Jmaxx[id] = Jmax;

    cp[id] = initci;
    cjsr[id] = initcj;
#ifdef ___DETERMINISTIC
    c1[id] = 1;
    c2[id] = 0;
    i1ca[id] = 0;
    i1ba[id] = 0;
    i2ca[id] = 0;
    i2ba[id] = 0;

    fryr1[id] = 0.03;
    fryr2[id] = 0;
    fryr3[id] = 0;

#else
    ryr1[id] = 0 + int(5.0 * xorshift(&xsx[id], &xsy[id], &xsz[id], &xsw[id]) / (double)(UINT_MAX));
    ryr2[id] = 0;
    ryr3[id] = 0;
    nryr[id] = 100;
    for (int j = 0; j < NoCaL; j++)
      y[id * NoCaL + j] = 2;
#endif

    // *) xw: j_ryr
    j_ryr[id] = 0;

#ifdef ___UNIFORM
    double r = 0; // *) xw: the vp is always vp_ave
#else
    double r = calcvp(0, 0.3, -0.8, 0.8, id); //Gaussian distribution (0,0.3) range(-0.8~0.8)
#endif
    vp[id] = vp_ave * (1 + r);


#ifndef __RYR_UNIFORM // *)xw: use the r parameter directlly 
    sigma[id] = 1 + calcvp(0, 0.2, -0.8, 0.8, id); // will be used on nryr
    // Jmaxx[id]=Jmax*(sigma[id]);
#endif


    // tubule_flag[id] = 1.0;

    int kk = id / nxny;
    kk = kk * finemesh + finemesh / 2;
    int modi = id % nxny;
    int jj = modi / nx;
    jj = jj * finemesh + finemesh / 2;
    int ii = modi % nx;
    ii = ii * finemesh + finemesh / 2;
    crupos[id] = ii + jj * nnx + kk * nnxnny;
    cscp2[crupos[id]] = 1 / taup * vp[id] / vs;
  }

  iupave = icaave = incxave = irave = ileakave = icabkave = islcapave = 0;
  initialized = true;
}



/* initialise random generator with a different seed */
void CSubcell::srand(int sed)
{
  seed = sed;
#pragma ivdep
#pragma vector always
  for (int id = 0; id < n; id++)
  {
    xsx[id] = 123456789 + id + seed;
    xsy[id] = 362436069 + id * 100 + seed * 10;
    xsz[id] = 521288629 + id * 1000 + seed * 100;
    xsw[id] = 88675123 + id * 10000 + seed * 1000;
  }
  for (int id = 0; id < n; id++)
    for (int i = 0; i < 1000; i++)
      xorshift(&xsx[id], &xsy[id], &xsz[id], &xsw[id]);
}

CSubcell::~CSubcell()
{
  if (initialized)
  {
    delarray();
  }
}


// Thu 25 Dec 2025 04:21:46 PM CST
// verify if all memory is properly handled at the end of simulations.
// Verify with Valgrind if possible.

void CSubcell::delarray(void)
{
  delete [] ci;
  delete [] cs;
  delete [] cp;
  delete [] cjsr;
  delete [] cnsr;
  //mito
  delete [] psi_mito ;
  delete [] ca_mito ; 
  delete [] Pi_mito ;
  delete [] H_mito ;
  delete [] ADP_mito ;
  delete [] NADH_mito ; 
  delete [] ISO ;
  delete [] AKG ; 
  delete [] SCOA ; 
  delete [] SUCC ;
  delete [] FUM ; 
  delete [] MAL ;
  delete [] OAA ; 
  delete [] NADPH_mito ;
  delete [] SO2_mito ;
  delete [] H2O2_mito ; 
  delete [] GSH_mito ;
  delete [] GSSG_mito ; 
  delete [] TRXSH2_mito ; 
  delete [] PSSG_mito ; 
  //cyto metabolic/redox
  delete [] ATP_cyto ;
  delete [] ADP_cyto ;
  delete [] SO2_cyto ;
  delete [] H2O2_cyto ;
  delete [] GSH_cyto ;
  delete [] GSSG_cyto ;
  delete [] J_H2O2_D ; 
  delete [] TRXSH2_cyto ; 
  delete [] PSSG_cyto ; 
  delete [] J_ATP_D ;
  delete [] ATP_prod_rate ;
  delete [] CRU_producer_status ;
  delete [] impair_status_map ;
  delete [] CRU_mito_assignment ;
  delete [] ATP_impair ; 
  delete [] CRU_type ;
  delete [] mito_Jflux_cp ;
  delete [] mito_Jflux_cs ;
  delete [] mito_Jflux_ci ; 
  delete [] mito_NCXflux_ci ;
  delete [] mcu_cleft_frac ; 
  delete [] mcu_subsl_frac ; 
  //diagnostic
  delete [] mito_f ; 
  delete [] cyto_f ; 

#ifdef ___DETERMINISTIC
  delete [] c1;
  delete [] c2;
  delete [] i1ca;
  delete [] i1ba;
  delete [] i2ca;
  delete [] i2ba;

  delete [] fryr1;
  delete [] fryr2;
  delete [] fryr3;
#else
  delete [] ryr1;
  delete [] ryr2;
  delete [] ryr3;
  delete [] nryr;
  delete [] y;
#endif

  // *) xw: clear the output currents matrix
  delete [] j_serca;
  delete [] j_ryr;
  delete [] ica_array;
  delete [] ica_array_ci;
  delete [] ica_array_sl;
  delete [] ncx_array;
  delete [] icabk_array;
  delete [] jpca_array;
  delete [] tubule_flag;

#ifdef ___NCX
  delete [] ncx_array_sl;
#endif

  delete [] cati;
  //      delete [] cats;

  delete [] Jmaxx;

#ifndef __RYR_UNIFORM
  delete[] sigma;
#endif

  delete [] vp;
  delete [] cscp1;
  delete [] cscp2;
  delete [] Itr;

  delete [] Ici;
  delete [] Icnsr;

#ifdef ___NO_CS_BUFFER
  delete [] csmn;
#else
  delete [] Ics;
  delete [] Idps;
#endif
  delete [] crupos;

  delete [] xsx;
  delete [] xsy;
  delete [] xsz;
  delete [] xsw;


  delete [] Tropc_vec     ;
  delete [] CaM_vec       ;
  delete [] Myosin_Ca_vec ;
  delete [] Myosin_Mg_vec ;
  delete [] SRB_vec       ;

}




// Thu 25 Dec 2025 04:18:22 PM CST; comment:
// THis function is no longer used and thus DEPERCATED since 2019
// please use with care!
// Avoid using operator = to copy instances whenever possible;
// use (smart) pointers instead
CSubcell& CSubcell::operator=(const CSubcell& sc)
{
  if (&sc == this)return (*this);
  if (initialized)
  {
    delarray();
  }
  //constructor
  dt = sc.dt;
  nx = sc.nx;
  ny = sc.ny;
  nz = sc.nz;
  finemesh = sc.finemesh;
  xi = sc.xi;
  // *) xw: set the layer from outside
  layer = sc.layer;
  n_tubule  = sc.n_tubule;
  jnak_ATP  = sc.jnak_ATP;
  cao = sc.cao;
  vup = sc.vup;
  kup = sc.kup;
  KNSR = sc.KNSR;
  // vnaca = sc.vnaca;
  Jmax = sc.Jmax;
  gca = sc.gca;

  gcabk = sc.gcabk;
  qslcap = sc.qslcap;
  gleak = sc.gleak;
  BCSQN = sc.BCSQN;

  Kc = sc.Kc;
  nM = sc.nM;
  nD = sc.nD;
  hh = sc.hh;
  KK = sc.KK;
  rhoinf = sc.rhoinf;

  Ku = sc.Ku;
  Kb = sc.Kb;
  tauu = sc.tauu;
  taub = sc.taub;
  tauc1 = sc.tauc1;
  tauc2 = sc.tauc2;
  BCSQN0 = sc.BCSQN0;

  //#ifdef ___SIGMOID
  Kcp = sc.Kcp;
  pedk12 = sc.pedk12;
  pedk43 = sc.pedk43;
  //#endif
  NoCaL = sc.NoCaL;
#ifdef ___NCX
  NCXalpha = sc.NCXalpha;
#endif

  MaxSR = sc.MaxSR;
  MinSR = sc.MinSR;
  ec50SR = sc.ec50SR;
  hkosrca = sc.hkosrca;


  init();

  //initial conditions
#pragma ivdep
#pragma vector always
  for (int id = 0; id < nn; id++)
  {
    ci[id] = sc.ci[id];
    cs[id] = sc.cs[id];
    cati[id] = sc.cati[id];
    //      cats[id]=sc.cats[id];
    cnsr[id] = sc.cnsr[id];
    Icnsr[id] = sc.Icnsr[id];
#ifdef ___NO_CS_BUFFER
    csmn[id] = sc.csmn[id];
#else
    Ics[id] = sc.Ics[id];
    Idps[id] = sc.Idps[id];
#endif
    // *) xw: j_serca and j_ryr and ica and ncx for ouput the data for each milisecond;
    // *) xw: tubule_flag is for cleft area and sacrolemmal area currents opening and closing
    j_serca[id] = sc.j_serca[id];
    ncx_array[id] = sc.ncx_array[id];
    icabk_array[id] = sc.icabk_array[id];
    jpca_array[id] = sc.jpca_array[id];

    cscp1[id] = sc.cscp1[id];
    cscp2[id] = sc.cscp2[id];
    Itr[id] = sc.Itr[id];
  }

   for (int id = 0; id < n; ++id)
  {
    ATP_cyto[id] = sc.ATP_cyto[id] ; 
    ADP_cyto[id] = sc.ADP_cyto[id] * 1e-3; //convert from micromolar (us) to mM (Kc) 
  }

 for (int id = 0; id < n_mito; ++id)
  {
    psi_mito[id] = sc.psi_mito[id] ; 
    ca_mito[id] = sc.ca_mito[id] ;
  }

#pragma ivdep
#pragma vector always
  for (int id = 0; id < n; id++)
  {
    Jmaxx[id] = sc.Jmaxx[id];
#ifndef __RYR_UNIFORM
    sigma[id] = sc.sigma[id]; // *)xw: define sc.sigma
#endif
    cp[id] = sc.cp[id];
    cjsr[id] = sc.cjsr[id];
#ifdef ___DETERMINISTIC
    c1[id] = sc.c1[id];
    c2[id] = sc.c2[id];
    i1ca[id] = sc.i1ca[id];
    i1ba[id] = sc.i1ba[id];
    i2ca[id] = sc.i2ca[id];
    i2ba[id] = sc.i2ba[id];

    fryr1[id] = sc.fryr1[id];
    fryr2[id] = sc.fryr2[id];
    fryr3[id] = sc.fryr3[id];
#else
    ryr1[id] = sc.ryr1[id];
    ryr2[id] = sc.ryr2[id];
    ryr3[id] = sc.ryr3[id];
    nryr[id] = sc.nryr[id];
    for (int j = 0; j < NoCaL; j++)
      y[id * NoCaL + j] = sc.y[id * NoCaL + j];
#endif

    // *) xw: j_serca and j_ryr and ica and ncx for ouput the data for each milisecond;
    // *) xw: tubule_flag is for cleft area and sacrolemmal area currents opening and closing
    j_ryr[id] = sc.j_ryr[id];
    ica_array[id] = sc.ica_array[id];

#ifndef __UNIFORM_TUBULE
    tubule_flag[id] = sc.tubule_flag[id];
    hp_ryr = sc.hp_ryr;
#endif

#ifdef ___NCX
    ncx_array_sl[id] = sc.ncx_array_sl[id];  // updated [n] -> [id]; based on reviewer's comment; Thu 25 Dec 2025 04:17:29 PM CST
#endif

    vp[id] = sc.vp[id];
    cscp2[crupos[id]] = sc.cscp2[crupos[id]];
    Ici[id] = sc.Ici[id];
  }

#pragma ivdep
#pragma vector always
  for (int id = 0; id < n; id++)
  {
    xsx[id] = sc.xsx[id];
    xsy[id] = sc.xsy[id];
    xsz[id] = sc.xsz[id];
    xsw[id] = sc.xsw[id];
  }
  return (*this);
}

void CSubcell::pace(double v, double nai)
{
  iupave = icaave = incxave = irave = ileakave = icabkave = islcapave = 0;

#ifndef ___NO_DIFFUSION
  //set diffusion terms
  computeIci();//diffusion ci
  computeIcnsr();//diffusion cnsr
#ifdef ___NO_CS_BUFFER
  computecsmn();//diffusion cs
#else
  computeIcs();//diffusion cs
#endif
#endif

  LTCC_unitary  ICaL_unitary(v);

  double sumica = 0;

  double sumir = 0;

  inaca NCX(nai, nao, v, cao); // this also calculates  NCX (ca independent part)
  int total_ICaL_open = 0;
  double sum_jnaca_j_flux = 0;
  double sum_j_jcabk = 0;
  double sum_j_jslcap = 0;

  ICaT_tot = ICaT_scale * icat_class.compute_ICaT(v, dt);  //// 9:34:09, Wed, 29-April-2020, By Haibo
  double ICaT_per_CRU = ICaT_tot / NUM_Ttubule;

  #pragma omp parallel for reduction(+: total_ICaL_open) schedule(auto)

  for (int id = 0; id < NUM_Ttubule; id++)
  {
    int NL = 0;

    int id_tt = tubule_ID_vec[id];
    // if (tubule_flag[id_tt] == 1.0) {
    if (LTCC_alpha > 0) {
      NL = ical13_vec[id_tt].update_ical13_stochastic_version_2(dt, v, cp[id_tt]);
      // // 9:35:13, Wed, 29-April-2020, By Haibo
      ica_array[id_tt] = ICaL_scale * gca * ICaL_unitary.compute_LTCC_unitary(cp[id_tt], cao) * NL;  // per Vp volume
      total_ICaL_open += NL;
    } else {
      ica_array[id_tt] = 0.0;
    }

    if (LTCC_beta > 0) {
      NL = ical13_vec_sl[id_tt].update_ical13_stochastic_version_2(dt, v, cs[id_tt]);
      // // 9:35:13, Wed, 29-April-2020, By Haibo
      ica_array_sl[id_tt] = ICaL_scale * gca * ICaL_unitary.compute_LTCC_unitary(cs[id_tt], cao) * NL;
      ica_array_sl[id_tt] = ica_array_sl[id_tt] * vp[id_tt] / vs;  // per (cleft) Vp volume converted to SL volume (vs)
      total_ICaL_open += NL;
    } else {
      ica_array_sl[id_tt] = 0.0;
    }

    if (LTCC_gamma > 0) {
      NL = ical13_vec_ci[id_tt].update_ical13_stochastic_version_2(dt, v, ci[id_tt]);
      // // 9:35:13, Wed, 29-April-2020, By Haibo
      ica_array_ci[id_tt] = ICaL_scale * gca * ICaL_unitary.compute_LTCC_unitary(ci[id_tt], cao) * NL;
      ica_array_ci[id_tt] = ica_array_ci[id_tt] * vp[id_tt] / vi;  // per (cleft) Vp volume converted to cytosolic volume (vi)
      total_ICaL_open += NL;
    } else {
      ica_array_ci[id_tt] = 0.0;
    }

    // ncx_array_sl [id_tt] = tubule_flag[id_tt] * NCXalpha * NCX.compute_NCX(nai, nao, cp[id_tt], cao)  * vs / vp[id_tt];

    // }
  }

  num_open_ICaL = total_ICaL_open;

  //Compute ATP and Mito initial fluxes - Moved before CRU loop so MCU and NCX fluxes can alter cp and ci concentrations 
  double sum_ca_mito = 0, sum_psi_mito = 0, sum_cp_prod = 0; //TEST
  double sum_J_uni = 0, sum_jNCX_m = 0, sum_Jflux_cp = 0, sum_NCXflux_ci = 0; //TEST
  double sum_pH = 0, sum_Dp = 0, sum_NADH = 0, sum_NADPH = 0;
  double sum_Pi = 0, sum_GSHm = 0, sum_VANT = 0, sum_VGSS = 0;
  double mn_psi = 0, mn_VGSS = 0, mn_CIT = 0, mn_VNADP = 0;
  double sSO2m=0, sSO2c=0, sH2O2m=0, sH2O2c=0, sGSHc=0, sGSSGm=0, sPSSGc=0, sTRXc=0;
  double sISO=0, sAKGx=0, sSCOA=0, sSUCC=0, sFUM=0, sMAL=0, sOAA=0;
  double sVGRm=0, sVGPXm=0, sVGRXm=0, sVGST=0, sVPSSGm=0;
  double sMnSOD=0, sCuZnSOD=0, strROS=0, sdifH2O2=0, sCat=0, sTHD=0, sIMAC=0;
  double sADPm=0, sPim=0, sVNaH=0, sVNam_whole=0, sVPiC=0, sATPase=0, sADPprod=0;
  double sCS=0, sIDH=0, sKGDH=0, sMDH=0, sSDH=0;
  double tVHNe=0, tVHSDH=0, tVHu=0, tVANT=0, tVleak=0, tNCX=0, tJuni=0, tIMAC=0;
  double vnam_mn=0, ca_mn=0, pH_mn=0;  int ty_mn=0;
  double atp_min=1e30, atp_max=-1e30;
  //logging fluxes/outputs per CRU type
  double sCa[3] = {0,0,0}, sPsi[3] = {0,0,0}, sCp[3] = {0,0,0}, sJ[3] = {0,0,0}, spH[3] = {0,0,0} ; 
  double sVNam[3] = {0,0,0}, sNADH[3] = {0,0,0} ;
  double sVKGDH_t[3]={0,0,0}, sVMDH_t[3]={0,0,0};
  double sVANT_t[3] = {0,0,0}, sADPc_t[3] = {0,0,0}, sATPm_t[3]={0,0,0} ;
  double sATPc_t[3]={0,0,0}, sVATPase_t[3]={0,0,0}, sPim_t[3]={0,0,0};
  double sKGa_t[3]={0,0,0}, sKGph_t[3]={0,0,0}, sKGsub_t[3]={0,0,0}, sKGnad_t[3]={0,0,0};
  double sVa_t[3]={0,0,0},  sVb_t[3]={0,0,0},   sIDnad_t[3]={0,0,0}, sIDca_t[3]={0,0,0};
  double sAKG_t[3]={0,0,0}, sISO_t[3]={0,0,0};
  double sdNADH = 0, sVNO = 0, snetH = 0 ;
  static double acc_cp[3] = {0,0,0}, acc_J[3] = {0,0,0}, acc_NCX[3] = {0,0,0};
  static long   acc_n[3]  = {0,0,0};
  //ROS 
  double sSO2c_t[3] = {0,0,0}, sIMAC_t[3] = {0,0,0};
   double sSO2m_t[3]={0,0,0}, sH2O2m_t[3]={0,0,0};
  double sGSHm_t[3]={0,0,0}, sGSSGm_t[3]={0,0,0};
  double sMnSOD_t[3]={0,0,0}, sCat_t[3]={0,0,0}, sGPXm_t[3]={0,0,0}, strROS_t[3]={0,0,0};
  double sVNO_t[3]={0,0,0}, sVHu_t[3]={0,0,0}, sVleak_t[3]={0,0,0}, sVIDH_t[3]={0,0,0};
  int mn_psi_id = 0 ;
  int  nTy[3] = {0,0,0};


  //initialize ATP and mito flux arrays with zeros 
  for (int id = 0; id < n; ++ id) {
    ATP_prod_rate[id] = 0;
    mito_Jflux_cp[id] = 0; 
    mito_Jflux_cs[id] = 0 ;
    mito_Jflux_ci[id] = 0 ;
    mito_NCXflux_ci[id] = 0 ;
  }

  //Mito integration loop, mito fluxes only (VGST reads both GSH_cyto and mito) 
  #pragma omp parallel for schedule(static)
  for (int id_mito = 0; id_mito < n_mito; ++id_mito){
    //Extract cleft Ca and cai from 'producer' CRUs 
    int prod_id = CRU_producer_status[id_mito] ;
    double ca_cleft_prod = cp[prod_id] * 1e-3 ; //convert from micromolar (us) to mM (Kc) 
    double ca_subsl_prod = cs[prod_id] * 1e-3 ; //convert from micromolar (us) to mM (KC) 
    double cai_prod = ci[prod_id] * 1e-3 ; //convert from micromolar (us) to mM (Kc) 
    double mito_psi = psi_mito[id_mito] ;
    double mito_ca = ca_mito[id_mito] ; 
    // Convert ATP 
    double ATP_mM = ATP_cyto[prod_id] * 1e-3 ; // uM array -> mM for K-C
    //Map SVs 
    Mito::MitoSVs y ; 
    y.ca_mito  = ca_mito[id_mito];
    y.ADP_mito = ADP_mito[id_mito];
    y.psi_mito = psi_mito[id_mito];
    y.NADH_mito = NADH_mito[id_mito];
    y.H_mito = H_mito[id_mito];
    y.Pi_mito = Pi_mito[id_mito];
    y.ISO = ISO[id_mito];
    y.AKG = AKG[id_mito];
    y.SCOA = SCOA[id_mito];
    y.SUCC = SUCC[id_mito];
    y.FUM = FUM[id_mito];
    y.MAL = MAL[id_mito];
    y.OAA = OAA[id_mito];
    y.NADPH_mito = NADPH_mito[id_mito];
    y.SO2_mito = SO2_mito[id_mito];
    y.H2O2_mito = H2O2_mito[id_mito];
    y.GSH_mito = GSH_mito[id_mito];
    y.GSSG_mito = GSSG_mito[id_mito];
    y.TRXSH2_mito = TRXSH2_mito[id_mito];
    y.PSSG_mito = PSSG_mito[id_mito];
    // cytosolic states - ADP + Cyto variables needed by redox transfer 
    y.ADP_cyto    = mito.TAN_cyto - ATP_mM;      // mM, bound to ATP
    y.SO2_cyto    = SO2_cyto[prod_id];   // V_IMAC, vtrROS
    y.H2O2_cyto   = H2O2_cyto[prod_id];  // VdifH2O2
    y.GSH_cyto    = GSH_cyto[prod_id];   // VGST
    //Calculate fluxes for MCU and mito NCX
    Mito::MitoFluxes f ; 
    double J_cleft = mcu_cleft_frac[id_mito] * mito.update_MCU(ca_cleft_prod, mito_psi, mito_ca) ; 
    double J_subsl = mcu_subsl_frac[id_mito] * mito.update_MCU(ca_subsl_prod, mito_psi, mito_ca) ; 
    double J_cyto = (1.0 - mcu_cleft_frac[id_mito] - mcu_subsl_frac[id_mito]) * mito.update_MCU(cai_prod, mito_psi, mito_ca) ; 
    double J_uni = J_cleft + J_subsl + J_cyto ;
    double jNCX_m = mito.update_NCX_mito(cai_prod, mito_psi, mito_ca) ;
    mito.update_mito_fluxes(y, {ATP_mM, J_uni,jNCX_m}, f);
    //hand fluxes to compartments and ATP
    mito_Jflux_cp[prod_id] = J_cleft * 1e3 * (V_mito / vp[prod_id]);
    mito_Jflux_cs[prod_id] = J_subsl * 1e3 * (V_mito / vs) ;
    mito_Jflux_ci[prod_id] = J_cyto  * 1e3 * (V_mito / vi) ;
    mito_NCXflux_ci[prod_id] = jNCX_m * 1e3 * (V_mito / vi) ;
    ATP_prod_rate[prod_id]   = f.VANT * mito.V_mito_over_V_cyto * 1e3 ;
    // Solve ODEs 
    double camito_dot = mito.ca_mito_buffer * (J_uni - jNCX_m) ;
    double ADPmito_dot = f.VANT - f.V_ATPase - f.VSL ; 
    double psimito_dot = (-(-f.VH_Ne - f.VH_SDH + f.VHu + f.VANT +  f.Vh_leak + jNCX_m + 2 * J_uni + f.V_IMAC) / mito.Cmito) ; 
    double NADHmito_dot = -f.V_NO + f.VIDH + f.VKGDH + f.VMDH - f.VTHD ; 
    double Hmito_dot = mito.beta_H_mito * (-f.VH_Ne - f.VH_SDH + f.VHu + f.VNaH + f.VPiC + f.Vh_leak) ;
    double Pimito_dot = -f.V_ATPase + f.VPiC - f.VSL ; 
    double ISO_dot = f.VACO - f.VIDH - f.VIDH_NADP ; 
    double AKG_dot = f.VIDH + f.VAAT - f.VKGDH + f.VIDH_NADP ; 
    double SCOA_dot = f.VKGDH - f.VSL ; 
    double SUCC_dot = f.VSL - f.VO2_SDH ;
    double FUM_dot = f.VO2_SDH - f.VFH ; 
    double MAL_dot = f.VFH - f.VMDH ; 
    double OAA_dot = f.VMDH - f.VCS - f.VAAT ; 
    double NADPHmito_dot = f.VIDH_NADP + f.VTHD - f.VGRm - f.VTxRm ;
    double SO2mito_dot = mito.shunt * (f.V_NO + f.VO2_SDH) - f.VMnSOD - f.vtrROS ;
    double H2O2mito_dot = f.VMnSOD - f.VdifH2O2 - f.VGPXm - f.VTxPXm ;
    double GSHmito_dot = f.VGRm - f.VGPXm - f.VGRXm + f.VGST - f.VPSSGm ; 
    double GSSGmito_dot = 0.5 * (f.VGPXm - f.VGRm) + f.VGRXm ; 
    double TRXSH2mito_dot = f.VTxRm - f.VTxPXm ;
    double PSSGmito_dot =  f.VPSSGm - f.VGRXm ; 

    //Update SVs
    ca_mito[id_mito] += camito_dot * dt ;  
    ADP_mito[id_mito] += ADPmito_dot * dt ;
    psi_mito[id_mito] += psimito_dot * dt ; 
    NADH_mito[id_mito] += NADHmito_dot * dt ; 
    H_mito[id_mito] += Hmito_dot * dt ; 
    Pi_mito[id_mito] += Pimito_dot * dt; 
    ISO[id_mito] += ISO_dot * dt;
    AKG[id_mito] += AKG_dot * dt;
    SCOA[id_mito] += SCOA_dot * dt;
    SUCC[id_mito] += SUCC_dot * dt;
    FUM[id_mito] += FUM_dot * dt;
    MAL[id_mito] += MAL_dot * dt;
    OAA[id_mito] += OAA_dot * dt ;
    NADPH_mito[id_mito] += NADPHmito_dot * dt ;
    SO2_mito[id_mito] += SO2mito_dot * dt ;
    H2O2_mito[id_mito] += H2O2mito_dot * dt ; 
    GSH_mito[id_mito] += GSHmito_dot * dt ; 
    GSSG_mito[id_mito] += GSSGmito_dot * dt ;
    TRXSH2_mito[id_mito] += TRXSH2mito_dot * dt ;
    PSSG_mito[id_mito] += PSSGmito_dot * dt ; 

    //Extract one mito for test
    if (id_mito == 0) {
      trace_ca_mito0 = ca_mito[0];      
      trace_psi_mito0 = psi_mito[0];
      trace_cp0 = ca_cleft_prod;         
      trace_Juni0 = J_uni;
      trace_jncx0 = jNCX_m;
      trace_cai0 = cai_prod;
      trace_atp0 = ATP_cyto[prod_id];
      trace_adp0 = ADP_cyto[prod_id];
      trace_VIDH0 = f.VIDH ; 
      trace_VKGDH0 = f.VKGDH ;
      trace_prod0 = ATP_prod_rate[prod_id] ; 
    }

    mito_f[id_mito] = f ; 
  }

  //Cyto Redox integration loop
  #pragma omp parallel for schedule(static)
  for (int id = 0; id < n; ++id){
    //Volume
    const int m = CRU_mito_assignment[id];
    const bool is_prod = (CRU_producer_status[m] == id);
    const double r = is_prod ? mito.V_mito_over_V_cyto_redox : 0.0;
    //Map SVs 
    Mito::MitoSVs y {}; 
    y.SO2_cyto = SO2_cyto[id];
    y.H2O2_cyto = H2O2_cyto[id];
    y.GSH_cyto = GSH_cyto[id];
    y.TRXSH2_cyto = TRXSH2_cyto[id];
    y.GSSG_cyto = GSSG_cyto[id] ; 
    y.PSSG_cyto = PSSG_cyto[id];
    //Compute fluxes 
    Mito::MitoFluxes f {}; 
    const Mito::MitoFluxes &fm = mito_f[CRU_mito_assignment[id]];
    mito.update_cyto_fluxes(y,f);
    //Solve ODEs 
    double SO2cyto_dot = r * fm.vtrROS - f.VCuZnSOD ; // r = gated V_mito_over_V_cyto
    double H2O2cyto_dot = f.VCuZnSOD + r * fm.VdifH2O2 - f.VGPX - f.VTxPX - f.Vcat ; // r = gated V_mito_over_V_cyto
    double GSHcyto_dot = f.VGR - f.VGPX - f.VGRX - r * fm.VGST - f.VPSSGi ; // r = gated V_mito_over_V_cyto
    double GSSGcyto_dot = 0.5 * (f.VGPX - f.VGR) + f.VGRX ;
    double TRXSH2cytodot = f.VTxR - f.VTxPX ;
    double PSSGcyto_dot = f.VPSSGi - f.VGRX ;
    //Update SVs
    SO2_cyto[id] += SO2cyto_dot * dt ;
    H2O2_cyto[id] += H2O2cyto_dot * dt ; 
    GSH_cyto[id] += GSHcyto_dot * dt ; 
    GSSG_cyto[id] += GSSGcyto_dot * dt ; 
    TRXSH2_cyto[id] += TRXSH2cytodot * dt ;
    PSSG_cyto[id] += PSSGcyto_dot * dt ; 
  }
  
  //Logging 
  for (int id_mito = 0; id_mito < n_mito; ++id_mito) {
      int prod_id = CRU_producer_status[id_mito] ;
      const Mito::MitoFluxes &f = mito_f[id_mito] ;
      double J_uni = f.J_uni, jNCX_m = f.V_mNCX ;
      double ca_cleft_prod = cp[prod_id] * 1e-3 ;
      int ty = CRU_type[prod_id]; // type of this mito's producer CRU
      double dNADH = -f.V_NO + f.VIDH + f.VKGDH + f.VMDH - f.VTHD ;
      double netH  = -f.VH_Ne - f.VH_SDH + f.VHu + f.VNaH + f.VPiC + f.Vh_leak ;
      sdNADH += dNADH ;
      sVNO   += f.V_NO ;
      snetH  += netH ;
      sNADH[ty] += NADH_mito[id_mito] ;

      if (id_mito == 0) {
        trace_mitoJfluxCp0   = mito_Jflux_cp[prod_id];   
        trace_mitoNCXfluxCi0 = mito_NCXflux_ci[prod_id];
      }

      //Test
      sum_ca_mito += ca_mito[id_mito];
      sum_psi_mito += psi_mito[id_mito];
      sum_cp_prod += ca_cleft_prod;
      sum_J_uni      += J_uni;
      sum_jNCX_m     += jNCX_m;
      sum_Jflux_cp   += mito_Jflux_cp[prod_id];
      sum_NCXflux_ci += mito_NCXflux_ci[prod_id];
      sSO2m  += SO2_mito[id_mito];      sSO2c  += SO2_cyto[prod_id];
      sH2O2m += H2O2_mito[id_mito];     sH2O2c += H2O2_cyto[prod_id];
      sGSHc  += GSH_cyto[prod_id];      sGSSGm += GSSG_mito[id_mito];
      sPSSGc += PSSG_cyto[prod_id];     sTRXc  += TRXSH2_cyto[prod_id];

      sMnSOD += f.VMnSOD;   sCuZnSOD += f.VCuZnSOD;
      strROS += f.vtrROS;   sdifH2O2 += f.VdifH2O2;
      sCat   += f.Vcat;     sTHD     += f.VTHD;     sIMAC += f.V_IMAC;

      sADPm    += ADP_mito[id_mito];   sPim    += Pi_mito[id_mito];
      sVNaH    += f.VNaH;              sVNam_whole += f.VNam;
      sVPiC    += f.VPiC;              sATPase += f.V_ATPase;
      sADPprod += ADP_cyto[prod_id];   // uM, producer-local

      sCS  += f.VCS;   sIDH += f.VIDH;   sKGDH += f.VKGDH;
      sMDH += f.VMDH;  sSDH += f.VO2_SDH;

      sISO += ISO[id_mito];   sAKGx += AKG[id_mito];  sSCOA += SCOA[id_mito];
      sSUCC += SUCC[id_mito]; sFUM += FUM[id_mito];   sMAL += MAL[id_mito];
      sOAA += OAA[id_mito];
      
      sVGRm += f.VGRm;   sVGPXm += f.VGPXm;   sVGRXm += f.VGRXm;
      sVGST += f.VGST;   sVPSSGm += f.VPSSGm;

      sSO2m_t[ty]  += SO2_mito[id_mito];    sH2O2m_t[ty] += H2O2_mito[id_mito];
      sGSHm_t[ty]  += GSH_mito[id_mito];    sGSSGm_t[ty] += GSSG_mito[id_mito];
      sMnSOD_t[ty] += f.VMnSOD;             sCat_t[ty]   += f.Vcat;
      sGPXm_t[ty]  += f.VGPXm;              strROS_t[ty] += f.vtrROS;
      sVNO_t[ty]   += f.V_NO;               sVHu_t[ty]   += f.VHu;
      sVleak_t[ty] += f.Vh_leak;            sVIDH_t[ty]  += f.VIDH;
      sATPc_t[ty] += ATP_cyto[prod_id]; sVATPase_t[ty] += f.V_ATPase; sPim_t[ty] += Pi_mito[id_mito];

      //TEST 3d Coupling
      double pH_l    = -log10(H_mito[id_mito]) + 3.0;
      double VGSS_l  = 0.5*(mito.Gt - GSH_mito[id_mito] - GSH_cyto[prod_id]
                            - 2*GSSG_mito[id_mito] - PSSG_mito[id_mito] - PSSG_cyto[prod_id]);
      double CIT_l   = 1.3 - AKG[id_mito] - SCOA[id_mito] - SUCC[id_mito] - FUM[id_mito]
                           - MAL[id_mito] - OAA[id_mito] - ISO[id_mito]*1.45045;
      double VNADP_l = mito.CNADP_mito - NADPH_mito[id_mito];

      sum_pH    += pH_l;
      sum_Dp    += psi_mito[id_mito] + 61.13 * pH_l;   // the invariant
      sum_NADH  += NADH_mito[id_mito];
      sum_NADPH += NADPH_mito[id_mito];
      sum_Pi    += Pi_mito[id_mito];
      sum_GSHm  += GSH_mito[id_mito];
      sum_VANT  += f.VANT;
      sum_VGSS  += VGSS_l;

      if (id_mito == 0 || VGSS_l  < mn_VGSS)  mn_VGSS  = VGSS_l;
      if (id_mito == 0 || CIT_l   < mn_CIT)   mn_CIT   = CIT_l;
      if (id_mito == 0 || VNADP_l < mn_VNADP) mn_VNADP = VNADP_l;
      if (id_mito == 0 || psi_mito[id_mito] < mn_psi) {
        mn_psi = psi_mito[id_mito]; mn_psi_id = id_mito;
        vnam_mn = f.VNam; ca_mn = ca_mito[id_mito]; pH_mn = pH_l; ty_mn = ty;
        tVHNe = f.VH_Ne;  tVHSDH = f.VH_SDH;  tVHu = f.VHu;  tVANT = f.VANT;
        tVleak = f.Vh_leak; tNCX = jNCX_m; tJuni = 2*J_uni; tIMAC = f.V_IMAC;
      }

      if (ty >= 0 && ty <= 2) {
        sCa[ty]  += ca_mito[id_mito];   sPsi[ty] += psi_mito[id_mito];
        sCp[ty]  += ca_cleft_prod;      sJ[ty]   += J_uni;   nTy[ty]++;
        spH[ty]  += pH_l;               sVNam[ty] += f.VNam;
        acc_cp[ty]  += ca_cleft_prod;   acc_J[ty] += J_uni;
        acc_NCX[ty] += jNCX_m;          acc_n[ty]++;
        sVANT_t[ty] += f.VANT ;         sADPc_t[ty] += ADP_cyto[prod_id] ; sATPm_t[ty] += mito.TAN_mito - ADP_mito[id_mito] ; 
        sSO2c_t[ty] += SO2_cyto[prod_id];   sIMAC_t[ty] += f.V_IMAC;
        sVKGDH_t[ty] += f.VKGDH;  sVMDH_t[ty]  += f.VMDH;
        sKGa_t[ty]   += f.VKGa;        sKGph_t[ty]  += f.KG_Dph;
        sKGsub_t[ty] += f.KG_Dsub;     sKGnad_t[ty] += f.KG_Dnad;
        sVa_t[ty]    += f.Va;          sVb_t[ty]    += f.Vb;
        sIDnad_t[ty] += f.ID_Dnad;     sIDca_t[ty]  += f.ID_Dca;
        sAKG_t[ty]   += AKG[id_mito];  sISO_t[ty]   += ISO[id_mito];
      }
  }


  #pragma omp parallel for reduction(+: sumica, sumir,sum_jnaca_j_flux,sum_j_jcabk,sum_j_jslcap) schedule(auto)
// #pragma ivdep
// #pragma vector always
  for (int id = 0; id < n; id++)
  {
    //L-double Ca current

    double Ica = ica_array[id];

    // sumica+=Ica;
    // *) xw: Ica [umol/L/ms], here the vp varies around vp_ave, so use the Ica*vp[id] [10^15*umol/ms]
    sumica += Ica * vp[id];  // calculate flux, vp may be heterogeneous

    // *) xw: output the Ica [uM/ms] for each CRU and each milisecond
    // ica_array[id] = Ica; // *)xw: [uM/ms]

    //release current Ir
#ifdef ___DETERMINISTIC
    double Po = fryr2[id] + fryr3[id];
#else
    // double Po = (RyR_vec[id].RyR_2 + RyR_vec[id].RyR_3) / 100.0;
    double Po = RyR_vec[id].Update_RyR_stochastic(dt, cp[id], cjsr[id]);
    // double Po = (ryr2[id] + ryr3[id]) / 100.0;
#endif


    double Ir = RyR_release_scale * RyR_vec[id].Jmax * Po * (cjsr[id] - cp[id]) / vp[id];
    sumir += Ir;
    j_ryr[id] = Ir; // [uM/ms]
    //Diffusion from proximal space to submembrane space Idps
    double kr = RyR_release_scale * RyR_vec[id].Jmax * Po / vp[id];

#ifdef ___NCX




    double jnaca = ncx_scale * tubule_flag[id] * NCXalpha * NCX.compute_NCX_version_2(v, nai, nao, cp[id], cao)  * vs / vp[id];  // per vs volume change to vp (dyadic space)

    // double jnaca = ncx_array_sl[id]; // *)xw: add the ouput of ncx sl
    sum_jnaca_j_flux += jnaca * vp[id];


    // -------Icabk (bac3*kground SL Ca flux) following Shannon --------------
    double eca = rtf2 * log(cao * 1000 / cp[id]);


    double icabk = gcabk * (v - eca); // current [A/F]  negative current
    //Icabk[A/F]*(Cm[pF]/(65*27*11*fine3))/(z*F[C/mol]*(vs*10-9/fine3)[ul])=Icabk*3.3286  -> *) xw: Cm ~ 310pF, larger than 110pF
    // double jcabk=icabk*3.3286;//coming in
    double jcabk = tubule_flag[id] * (BkCa_alpha) * icabk * Cmem * (1e10) * vs / vp[id]; //  *) xw: change the Cmem to GB model

    // -------Islcap (SL Ca pump) following Shannon --------------
    const double vmax = 2.2 * 0.01;
    const double km = 0.5;
    const double h = 1.6;

    // change tubule_flag to something else if finemesh >1 // 18:57:54, Wed, 12-December-2018, By Haibo
    double islcap = tubule_flag[id] * qslcap * vmax / (1 + pow(km / cp[id], h)); //
    // double jslcap=islcap*3.3286;//going out
    double jslcap = tubule_flag[id] * Cap_alpha * islcap *  Cmem * (1e10) * vs / vp[id]; //  *) xw: change the Cmem to GB model

    sum_j_jcabk += jcabk * vp[id];
    sum_j_jslcap += jslcap * vp[id];

    //Leak current Ileak
    const double KJSR = 500;
    double cjsr2 = cjsr[id] * cjsr[id];
    double Ileak = gleak * (cjsr2 * (cjsr[id] - cp[id])) / (cjsr2 + KJSR * KJSR);


    double junc_CaT = tubule_flag[id] * (alpha_CaT) * ICaT_per_CRU * Cmem  / (2.0 * F) / (1e-15 * vp[id]);


    double newcp = (cs[crupos[id]] + taup * (kr * cjsr[id] - Ica - junc_CaT + jnaca - jcabk - jslcap)) / (1 + taup * Jmaxx[id] * Po / vp[id]);
#else
    double newcp = (cs[crupos[id]] + taup * (kr * cjsr[id] - Ica)) / (1 + taup * Jmaxx[id] * Po / vp[id]);
#endif
    if (newcp <= 0)newcp = 0.00001;

    //Diffusion from NSR to JSR
    Itr[crupos[id]] = (cnsr[crupos[id]] - cjsr[id]) / tautr;

    //Nearest-nighbor diffusive current Ici, Ics, IcNSR
    //RyR


    //double m=MM*(nM*BCSQN-cB);
    //      double rhocp=rhoinf*pow(cp[id],hh)/(pow(KK,hh)+pow(cp[id],hh));
    //      double MMcp=(sqrt(1+8*rhocp*BCSQN)-1)/(4*rhocp*BCSQN);

    // RyR_vec[id].Update_RyR_stochastic(dt, cp[id], cjsr[id]);
    //update
    double dcjsr = get_jSR_inst_buffering(cjsr[id]) * (Itr[crupos[id]] - Ir * (vp[id] / vjsr) - Ileak * (vi / vjsr));

#ifdef ___NO_CS_BUFFER
    cscp2[crupos[id]] = vp[id] / (vs * taup);
    cscp1[crupos[id]] = cp[id] * cscp2[crupos[id]];
    //      cscp1[crupos[id]]=cp[id]*vp[id]/vs/taup;
    //      cscp2[crupos[id]]=1/taup*vp[id]/vs;
#else
    Idps[crupos[id]] = (cp[id] - cs[crupos[id]]) / taup;
#endif





#ifdef ___CPDIFF




    //Instantaneous buffering functions
    /*    const double KCAM = 7.0;
        const double BCAM = 24.0;
        const double KSR = 0.6;
        const double BSR = 47.0;
        const double KMCa = 0.033;
        const double BMCa = 140.0;
        const double KMMg = 3.64;
        const double BMMg = 140.0;
        const double KSLH = 0.3;
        const double BSLH = 13.4;

        double CAM = BCAM * KCAM / ((cp[id] + KCAM) * (cp[id] + KCAM));
        double SR = BSR * KSR / ((cp[id] + KSR) * (cp[id] + KSR));
        double MCa = BMCa * KMCa / ((cp[id] + KMCa) * (cp[id] + KMCa));
        double MMg = BMMg * KMMg / ((cp[id] + KMMg) * (cp[id] + KMMg));
        double SLH = BSLH * KSLH / ((cp[id] + KSLH) * (cp[id] + KSLH)); // only for cs
        double Betap = 1 / (1 + CAM + SR + MCa + MMg + SLH);*/


#ifdef ___DEBUG
    if (isnan(Idps[crupos[id]])) //(Idsi != Idsi)
    {
      cout << setprecision(10) << id << "\t" << Idps[crupos[id]] << "\t cp=" << cp[id] << "\t cs=" << cs[crupos[id]] << endl;
      bSTOP = true;
    }
#endif

#ifdef ___NCX
    //double dcp = get_cleft_caj_inst_buffering(cp[id])  * (Ir - Ica - junc_CaT + jnaca - jcabk - jslcap - Idps[crupos[id]] + Ileak * (vi / vp[id]));
    double dcp = get_cleft_caj_inst_buffering(cp[id])  * (Ir - Ica - junc_CaT + jnaca - jcabk - jslcap - Idps[crupos[id]] + Ileak * (vi / vp[id]) - mito_Jflux_cp[id]) ;
#else
    //double dcp = get_cleft_caj_inst_buffering(cp[id])  * (Ir - Ica - Idps[crupos[id]]); //Original no mito 
    double dcp = get_cleft_caj_inst_buffering(cp[id])  * (Ir - Ica - Idps[crupos[id]] - mito_Jflux_cp[id]); //subtracting uni 
#endif
    if (not CLAMP_Cai) {
      cp[id] += dcp * dt;
      if (cp[id] < 1e-5) cp[id] = 1e-5;
    }
#else
    if (not CLAMP_Cai)
      cp[id] = newcp;
#endif

    if (not CLAMP_Cai)
      cjsr[id] += dcjsr * dt;

  }


  double sumjup = 0;
  double sumjleak = 0;
  double sum_jnaca_sl = 0;
  double sum_jnaca_ci = 0;
  double sumjcabk = 0;
  double sumjslcap = 0;

  double sumica_sl = 0;
  double sumica_ci = 0;


  #pragma omp parallel for reduction(+: sumjup, sumjleak,sum_jnaca_sl,sumjcabk,sumjslcap,sum_jnaca_ci, sumica_ci, sumica_sl) schedule(auto)
// #pragma ivdep
// #pragma vector always
  for (int id = 0; id < nn; id++) 
  {
    //SERCA Uptake current Iup
    const double H = 1.787;
    double fSERCA_ATP = 1.0 ; 

    if (ATP_dependence_on) {
      fSERCA_ATP = 1.0 / (1.0 + ADP_cyto[id]/kiupprime + (1.0 + ADP_cyto[id]/kiup) * kmupATP/ATP_cyto[id]);
    } 
    double Iup = fSERCA_ATP * SERCA_scale * vup * (pow(ci[id] / kup, H) - pow(cnsr[id] / KNSR, H)) / (1 + pow(ci[id] / kup, H) + pow(cnsr[id] / KNSR, H));
    j_serca[id] = Iup; //  [uM/ms]s
  
    
    //Leak current Ileak
    const double KJSR = 500;
    double cjsr2 = cnsr[id] * cnsr[id];
    double Ileak = 0;//  0*gleak * (cjsr2 * (cnsr[id] - ci[id])) / (cjsr2 + KJSR * KJSR);

    double j_CaT = tubule_flag[id] * (1 - alpha_CaT - gamma_CaT) * ICaT_per_CRU * Cmem  / (2.0 * F) / (1e-15 * vs);
    double j_CaT_ci = tubule_flag[id] * (gamma_CaT) * ICaT_per_CRU * Cmem  / (2.0 * F) / (1e-15 * vi);


    // double jnaca = tubule_flag[id] * (1 - NCXalpha) * NCX.compute_NCX(nai, nao, cs[id], cao);
    double jnaca = ncx_scale * tubule_flag[id] * (1 - NCXalpha - NCX_gamma) * NCX.compute_NCX_version_2(v, nai, nao, cs[id], cao);   // per cs volume
    double jnaca_ci = ncx_scale * tubule_flag[id] * NCX_gamma * NCX.compute_NCX_version_2(v, nai, nao, ci[id], cao) * vs / vi; // per cs volume convert to ci volume (cytosolic)


    // ICa calculated from previous steps,
    double ICa_sl = ica_array_sl[id];  // per SL volume
    double ICa_ci = ica_array_ci[id];  // per Cytosol volume



    ncx_array[id] = jnaca;  // need new array for jnanca_ci;
    // -------Icabk (bac3*kground SL Ca flux) following Shannon --------------
    double eca = rtf2 * log(cao * 1000 / cs[id]);


    double icabk = gcabk * (v - eca); // current [A/F]  negative current
    //Icabk[A/F]*(Cm[pF]/(65*27*11*fine3))/(z*F[C/mol]*(vs*10-9/fine3)[ul])=Icabk*3.3286  -> *) xw: Cm ~ 310pF, larger than 110pF
    // double jcabk=icabk*3.3286;//coming in
    double jcabk = tubule_flag[id] * (1 - BkCa_alpha) * icabk * Cmem * (1e10); //  *) xw: change the Cmem to GB model
    icabk_array[id] = icabk; // *) xw: output [A/F]
    // -------Islcap (SL Ca pump) following Shannon --------------
    const double vmax = 2.2 * 0.01;
    const double km = 0.5;
    const double h = 1.6;

    // change tubule_flag to something else if finemesh >1 // 18:57:54, Wed, 12-December-2018, By Haibo
    double islcap = tubule_flag[id] * qslcap * vmax / (1 + pow(km / cs[id], h)); //
    // double jslcap=islcap*3.3286;//going out
    double jslcap = tubule_flag[id] * (1 - Cap_alpha) * islcap *  Cmem * (1e10); //  *) xw: change the Cmem to GB model
    jpca_array[id] = jslcap; // *) xw: output [uM/ms]


    //Instantaneous buffering functions
    /* const double KCAM = 7.0;
     const double BCAM = 24.0;
     const double KSR = 0.6;
     const double BSR = 47.0;
     const double KMCa = 0.033;
     const double BMCa = 140.0;
     const double KMMg = 3.64;
     const double BMMg = 140.0;
     const double KSLH = 0.3;
     const double BSLH = 13.4;

     //Troponin C dynamic buffering current ITCi and ITCs

     double CAM = BCAM * KCAM / ((ci[id] + KCAM) * (ci[id] + KCAM));
     double SR = BSR * KSR / ((ci[id] + KSR) * (ci[id] + KSR));
     double MCa = BMCa * KMCa / ((ci[id] + KMCa) * (ci[id] + KMCa));
     double MMg = BMMg * KMMg / ((ci[id] + KMMg) * (ci[id] + KMMg));
     double Betai = 1 / (1 + CAM + SR + MCa + MMg);*/

    const double BT = 70.0;
    const double kon = 0.0327;
    const double koff = 0.0196;

    double ITCi = kon * ci[id] * (BT - cati[id]) - koff * cati[id];

#ifdef ___EGTA
    const double konEGTA = 4E-3;
    const double koffEGTA = 2E-3;
    double IEGTAi = konEGTA * ci[id] * (BEGTA - caEGTAi[id]) - koffEGTA * caEGTAi[id];
    double IEGTAs = konEGTA * cs[id] * (BEGTA - caEGTAs[id]) - koffEGTA * caEGTAs[id];
#endif



    // double ITCs=kon*cs[id]*(BT-cats[id])-koff*cats[id];
    double ITCs = 0;

    //Diffusion from submembrane to myoplasm Idsi
    double Idsi = (cs[id] - ci[id]) / tausi;
#ifdef ___DEBUG
    if (isnan(Idsi)) //(Idsi != Idsi)
    {
      cout << setprecision(10) << id << "\t" << Idsi << "\t cs=" << cs[id] << "\t ci=" << ci[id] << endl;
      bSTOP = true;
    }
#endif


#ifdef ___NO_CS_BUFFER
#ifdef ___NO_DIFFUSION
    double newcs = (cscp1[id] + jnaca + ci[id] / tausi - ITCs + csmn[id] - jcabk - jslcap - j_CaT - ICa_sl) / (cscp2[id] + 1 / tausi);
#else
    double newcs = (cscp1[id] + jnaca + ci[id] / tausi - ITCs + csmn[id] - jcabk - jslcap - j_CaT - ICa_sl) / (cscp2[id] + 1 / tausi + taumninv);
#endif
    if (newcs <= 0)newcs = 0.00001; // to avoid div 0
#else


    /*    CAM = BCAM * KCAM / ((cs[id] + KCAM) * (cs[id] + KCAM));
        SR = BSR * KSR / ((cs[id] + KSR) * (cs[id] + KSR));
        MCa = BMCa * KMCa / ((cs[id] + KMCa) * (cs[id] + KMCa));
        MMg = BMMg * KMMg / ((cs[id] + KMMg) * (cs[id] + KMMg));
        double SLH = BSLH * KSLH / ((cs[id] + KSLH) * (cs[id] + KSLH)); // only for cs
        double Betas = 1 / (1 + CAM + SR + MCa + MMg + SLH);*/

#ifdef ___EGTA
    double dcs = get_submem_casl_inst_buffering(cs[id]) * (Idps[id] * vp[id] / vs + jnaca - Idsi - ITCs - IEGTAs + Ics[id] - jcabk - jslcap - j_CaT - ICa_sl - mito_Jflux_cs[id]);
#else
    double dcs = get_submem_casl_inst_buffering(cs[id]) * (Idps[id] * vp[id] / vs + jnaca - Idsi - ITCs + Ics[id] - jcabk - jslcap - j_CaT - ICa_sl - mito_Jflux_cs[id]);
#endif
#endif


#ifdef ___EGTA
    //double dci = get_cytosol_cai_inst_buffering(ci[id]) * (Idsi * (vs / vi) - Iup + jnaca_ci + Ileak - ITCi - IEGTAi + Ici[id] - j_CaT_ci - ICa_ci); //Original no mito NCX
    double dci = get_cytosol_cai_inst_buffering(ci[id]) * (Idsi * (vs / vi) - Iup + jnaca_ci + Ileak - ITCi - IEGTAi + Ici[id] - j_CaT_ci - ICa_ci + mito_NCXflux_ci[id] - mito_Jflux_ci[id]); //With mito NCX
    #else
    double dci = get_cytosol_cai_inst_buffering(ci[id]) * (Idsi * (vs / vi) - Iup + jnaca_ci + Ileak - ITCi + Ici[id] - j_CaT_ci - ICa_ci + mito_NCXflux_ci[id] - mito_Jflux_ci[id]); // With mito NCX 
    //double dci = get_cytosol_cai_inst_buffering(ci[id]) * (Idsi * (vs / vi) - Iup + jnaca_ci + Ileak - ITCi + Ici[id] - j_CaT_ci - ICa_ci); //Original no mito NCX

    // double dci = Idsi * (vs / vi) - Iup + Ileak + Ici[id] - 1000 * calculate_dynamic_buffer_cytosol(id, ci[id] / 1000.0, dt);
#endif

    double dcnsr = ((Iup - Ileak) * (vi / vnsr) - Itr[id] * (vjsr / vnsr) + Icnsr[id]);


    if (not CLAMP_Cai) {

      ci[id] += dci * dt;
      cati[id] += ITCi * dt;
#ifdef ___NO_CS_BUFFER
      cs[id] = newcs;
#else
      cs[id] += dcs * dt;
#endif
      //      cats[id]+=ITCs*dt;
      cnsr[id] += dcnsr * dt;

    }
#ifdef ___EGTA
    caEGTAi[id] += IEGTAi * dt;
    caEGTAs[id] += IEGTAs * dt;
#endif

    // *)xw: the sum of flux on surface, because they are 0 inside of the myocyte
    sumjup += Iup;
    sumjleak += Ileak;
    sum_jnaca_sl += jnaca;
    sum_jnaca_ci += jnaca_ci;
    sumjcabk += jcabk;
    sumjslcap += jslcap;

    sumica_sl += ICa_sl;
    sumica_ci += ICa_ci;

  }
  
  compute_J_ATP_D() ; //Compute Diffusion term for ATP 
  //Finish integrating ATP with clamp option , must be after SERCA and PMCA since they consume ATP
  double sum_serca_ATP = 0, sum_pmca_ATP = 0, sum_nak_ATP = 0 ;
  const double ATP_floor = 10.0;   // tuning only, uM
  #pragma omp parallel for reduction(+: sum_serca_ATP, sum_pmca_ATP, sum_nak_ATP) \
                           reduction(min: atp_min) reduction(max: atp_max) schedule(auto)
  for (int id = 0; id < n; ++id) {
    double jpca_ATP    = jpca_array[id] * (vs/vi); //ATP consumption from PMCA
    double j_nak_local = jnak_ATP * (n / (double)n_tubule) * tubule_flag[id]; //ATP consumption from Na/K
    //compute ATP consumption from Cortassa (2006) formulation
    double VATP_consum = 0.5 * j_serca[id] + jpca_ATP + j_nak_local ; //uM/ms, ATP consumption from SERCA computed inline here
    sum_serca_ATP += 0.5 * j_serca[id];
    sum_pmca_ATP  += jpca_ATP;
    sum_nak_ATP   += j_nak_local;
    //Integrate ATP and bind ADP to ATP
    if (ATP_clamp_on) {
      ATP_cyto[id] = ATP_clamp;
    } else {
      ATP_cyto[id] += dt * (J_ATP_D[id] + ATP_prod_rate[id] - VATP_consum);
      if (ATP_cyto[id] < ATP_floor) ATP_cyto[id] = ATP_floor;
    }
      if (ATP_cyto[id] < atp_min) atp_min = ATP_cyto[id];
      if (ATP_cyto[id] > atp_max) atp_max = ATP_cyto[id];
    ADP_cyto[id] = mito.TAN_cyto * 1e3 - ATP_cyto[id] ; //uM array

    if (id == CRU_producer_status[0]) {
      trace_consum0 = VATP_consum;
      trace_diff0   = J_ATP_D[id];
    }
  }



  double sum_ATP_all = 0, sum_ATP_nonprod = 0, sum_ATP_prod_ok = 0, sum_ATP_prod_imp = 0;
  int n_nonprod = 0, n_prod_ok = 0, n_prod_imp = 0;
   #pragma omp parallel for reduction(+: sum_ATP_all, sum_ATP_nonprod, sum_ATP_prod_ok, \
                                        sum_ATP_prod_imp, n_nonprod, n_prod_ok, n_prod_imp) \
                           schedule(auto)
  for (int id = 0; id < n; ++id) {
      sum_ATP_all += ATP_cyto[id];
      if (impair_status_map[id] == 0)      { sum_ATP_nonprod += ATP_cyto[id]; n_nonprod++; }
      else if (impair_status_map[id] == 1) { sum_ATP_prod_ok += ATP_cyto[id]; n_prod_ok++; }
      else                                   { sum_ATP_prod_imp += ATP_cyto[id]; n_prod_imp++; }
  }

  avg_ATP = sum_ATP_all / n;
  avg_ATP_serca = sum_serca_ATP / n;
  avg_ATP_pmca  = sum_pmca_ATP  / n;
  avg_ATP_nak   = sum_nak_ATP   / n;
  avg_ATP_nonprod = sum_ATP_nonprod / n_nonprod;
  avg_ATP_prod_ok = (n_prod_ok > 0) ? sum_ATP_prod_ok / n_prod_ok : 0;
  avg_ATP_prod_impaired = (n_prod_imp > 0) ? sum_ATP_prod_imp / n_prod_imp : 0;
  avg_ADP = mito.TAN_cyto * 1e3 - avg_ATP;
  avg_ca_mito = sum_ca_mito / n_mito;
  avg_psi_mito = sum_psi_mito / n_mito;
  avg_cp_prod = sum_cp_prod / n_mito;
  avg_J_uni      = sum_J_uni / n_mito;
  avg_jNCX_m     = sum_jNCX_m / n_mito;
  avg_Jflux_cp   = sum_Jflux_cp / n_mito;
  avg_NCXflux_ci = sum_NCXflux_ci / n_mito;
  avg_pH_mito  = sum_pH    / n_mito;
  avg_Dp       = sum_Dp    / n_mito;
  avg_NADH     = sum_NADH  / n_mito;
  avg_NADPH    = sum_NADPH / n_mito;
  avg_Pi_mito  = sum_Pi    / n_mito;
  avg_GSH_mito = sum_GSHm  / n_mito;
  avg_VANT     = sum_VANT  / n_mito;
  avg_VGSS     = sum_VGSS  / n_mito;
  min_psi_mito = mn_psi;  min_VGSS = mn_VGSS;
  min_CIT      = mn_CIT;  min_VNADP = mn_VNADP;
  irave = sumir / n;
  iupave = sumjup / nn;

  compute_J_H2O2_D() ; //Compute diffusion term for H2O2
  for (int id = 0; id < n; ++id) {
    H2O2_cyto[id] += dt * J_H2O2_D[id]; //Update state with diffusion coefficient in separate loop
  }

  //test
  for (int k = 0; k < 3; ++k) {
    n_mito_type[k]       = nTy[k];
    avg_ca_mito_type[k]  = nTy[k] ? sCa[k]  / nTy[k] : 0.0;
    avg_psi_mito_type[k] = nTy[k] ? sPsi[k] / nTy[k] : 0.0;
    avg_cp_type[k]       = nTy[k] ? sCp[k]  / nTy[k] : 0.0;
    avg_Juni_type[k]     = nTy[k] ? sJ[k]   / nTy[k] : 0.0;
    avg_pH_type[k] = nTy[k] ? spH[k]  / nTy[k] : 0.0;
    avg_NADH_type[k]  = nTy[k] ? sNADH[k]/nTy[k]   : 0.0;
    avg_VANT_type[k]  = nTy[k] ? sVANT_t[k]/nTy[k] : 0.0;
    avg_ADPc_type[k]  = nTy[k] ? sADPc_t[k]/nTy[k] : 0.0;
    avg_ATPm_type[k]  = nTy[k] ? sATPm_t[k]/nTy[k] : 0.0 ;
    avg_SO2m_type[k]  = nTy[k] ? sSO2m_t[k]/nTy[k] : 0.0;
    avg_H2O2m_type[k] = nTy[k] ? sH2O2m_t[k]/nTy[k]: 0.0;
    avg_GSHm_type[k]  = nTy[k] ? sGSHm_t[k]/nTy[k] : 0.0;
    avg_GSSGm_type[k] = nTy[k] ? sGSSGm_t[k]/nTy[k]: 0.0;
    avg_VNO_type[k]   = nTy[k] ? sVNO_t[k]/nTy[k]  : 0.0;
    avg_VIDH_type[k]  = nTy[k] ? sVIDH_t[k]/nTy[k] : 0.0 ;
    avg_VKGDH_type[k] = nTy[k] ? sVKGDH_t[k]/nTy[k] : 0.0 ;
    avg_VMDH_type[k] = nTy[k] ? sVMDH_t[k]/nTy[k] : 0.0 ;
    avg_ATPc_type[k]    = nTy[k] ? sATPc_t[k]/nTy[k]    : 0.0;
    avg_VATPase_type[k] = nTy[k] ? sVATPase_t[k]/nTy[k] : 0.0;
    avg_Pim_type[k]     = nTy[k] ? sPim_t[k]/nTy[k]     : 0.0;
  } 


  {
      
    static long pstep = 0;
    if (pstep % 5000 == 0) {

      double sSERCA_t[3]={0,0,0}, sPMCA_t[3]={0,0,0}, sNAK_t[3]={0,0,0};
      int nCRU_t[3]={0,0,0}, nTub_t[3]={0,0,0};
      double sSO2c_p = 0, sSO2c_np = 0, sH2O2c_p = 0, sH2O2c_np = 0;
      double mxSO2c_np = 0, mxH2O2c_np = 0;
      int nP = 0, nNP = 0;
      double gsh_c_tot = 0, gsh_m_tot = 0;
      for (int id = 0; id < n; ++id) {
        int t = CRU_type[id];
        sSERCA_t[t] += 0.5 * j_serca[id];
        sPMCA_t[t]  += jpca_array[id] * (vs/vi);
        sNAK_t[t]   += jnak_ATP * (n/(double)n_tubule) * tubule_flag[id];
        nCRU_t[t]++;
        gsh_c_tot += GSH_cyto[id] + 2.0*GSSG_cyto[id] + PSSG_cyto[id];
        const int mm = CRU_mito_assignment[id];
        if (CRU_producer_status[mm] == id) {
          sSO2c_p  += SO2_cyto[id];
          sH2O2c_p += H2O2_cyto[id];
          ++nP;
        } else {
          sSO2c_np  += SO2_cyto[id];
          sH2O2c_np += H2O2_cyto[id];
          if (SO2_cyto[id]  > mxSO2c_np)  mxSO2c_np  = SO2_cyto[id];
          if (H2O2_cyto[id] > mxH2O2c_np) mxH2O2c_np = H2O2_cyto[id];
          ++nNP;
        }
        if (tubule_flag[id] == 1.0) nTub_t[t]++;
      }
      for (int i = 0; i < n_mito; ++i)
        gsh_m_tot += GSH_mito[i] + 2.0*GSSG_mito[i] + PSSG_mito[i];
      const double gsh_tot = V_mito * gsh_m_tot + vi * gsh_c_tot;
      static double gsh_tot_0 = 0.0;
      if (gsh_tot_0 == 0.0) gsh_tot_0 = gsh_tot;

      if (pstep % 100000 == 0)
      printf("\n%9s %7s %7s %6s %7s | %8s %7s | %6s %6s %7s %7s | %7s %6s %5s | %9s %7s\n",
               "t(ms)","psi","psiMIN","pH","Dp","ca_m(nM)","cai(uM)",
               "NADH","NADPH","GSHm","VGSSmin","ATP","ADP","A/D","VANT","demand");

      printf("%9.1f %7.2f %7.2f %6.3f %7.2f | %8.1f %7.3f | %6.4f %6.4f %7.4f %7.5f | %7.1f %6.1f %5.1f | %9.3e %7.4f\n",
             pstep*dt, avg_psi_mito, min_psi_mito, avg_pH_mito, avg_Dp,
             avg_ca_mito*1e6, compute_avg_ci(),
             avg_NADH, avg_NADPH, avg_GSH_mito, min_VGSS,
             avg_ATP, avg_ADP, avg_ATP/avg_ADP,
             avg_VANT, avg_ATP_serca + avg_ATP_pmca + avg_ATP_nak);

      printf("          byType: psi %7.2f %7.2f %7.2f | ca_m %7.1f %7.1f %7.1f | pH %6.3f %6.3f %6.3f | VNam %7.3f %7.3f %7.3f | Juni %9.3e %9.3e %9.3e | jNCX %.3e %.3e %.3e | cpAvg %9.3e %9.3e %9.3e | n %4d %4d %4d\n",
             avg_psi_mito_type[0], avg_psi_mito_type[1], avg_psi_mito_type[2],
             avg_ca_mito_type[0]*1e6, avg_ca_mito_type[1]*1e6, avg_ca_mito_type[2]*1e6,
             avg_pH_type[0], avg_pH_type[1], avg_pH_type[2],
             nTy[0] ? sVNam[0]/nTy[0] : 0.0, nTy[1] ? sVNam[1]/nTy[1] : 0.0, nTy[2] ? sVNam[2]/nTy[2] : 0.0,
             acc_n[0] ? acc_J[0]/acc_n[0] : 0.0, acc_n[1] ? acc_J[1]/acc_n[1] : 0.0, acc_n[2] ? acc_J[2]/acc_n[2] : 0.0,
             acc_n[0] ? acc_NCX[0]/acc_n[0] : 0.0, acc_n[1] ? acc_NCX[1]/acc_n[1] : 0.0, acc_n[2] ? acc_NCX[2]/acc_n[2] : 0.0, 
             acc_n[0] ? acc_cp[0]/acc_n[0] : 0.0, acc_n[1] ? acc_cp[1]/acc_n[1] : 0.0, acc_n[2] ? acc_cp[2]/acc_n[2] : 0.0,
             n_mito_type[0], n_mito_type[1], n_mito_type[2]);

      printf("          perTy : NADH %.4f %.4f %.4f\n",
              nTy[0] ? sNADH[0]/nTy[0] : 0.0,
              nTy[1] ? sNADH[1]/nTy[1] : 0.0,
              nTy[2] ? sNADH[2]/nTy[2] : 0.0) ;

      printf("          demTy : VANT %.4e %.4e %.4e | ADPc %7.1f %7.1f %7.1f | ATPm %7.4f %7.4f %7.4f\n",
             nTy[0] ? sVANT_t[0]/nTy[0] : 0.0, nTy[1] ? sVANT_t[1]/nTy[1] : 0.0, nTy[2] ? sVANT_t[2]/nTy[2] : 0.0,
             nTy[0] ? sADPc_t[0]/nTy[0] : 0.0, nTy[1] ? sADPc_t[1]/nTy[1] : 0.0, nTy[2] ? sADPc_t[2]/nTy[2] : 0.0,
             nTy[0] ? sATPm_t[0]/nTy[0] : 0.0, nTy[1] ? sATPm_t[1]/nTy[1] : 0.0, nTy[2] ? sATPm_t[2]/nTy[2] : 0.0) ;

      printf("          byROS : SO2c %9.3e %9.3e %9.3e | IMAC %9.3e %9.3e %9.3e\n",
             nTy[0] ? sSO2c_t[0]/nTy[0] : 0.0, nTy[1] ? sSO2c_t[1]/nTy[1] : 0.0, nTy[2] ? sSO2c_t[2]/nTy[2] : 0.0,
             nTy[0] ? sIMAC_t[0]/nTy[0] : 0.0, nTy[1] ? sIMAC_t[1]/nTy[1] : 0.0, nTy[2] ? sIMAC_t[2]/nTy[2] : 0.0);    

      printf("          roxTy : SO2m %9.3e %9.3e %9.3e | H2O2m %9.3e %9.3e %9.3e | GSH/GSSG %7.2f %7.2f %7.2f\n",
        nTy[0]?sSO2m_t[0]/nTy[0]:0.0, nTy[1]?sSO2m_t[1]/nTy[1]:0.0, nTy[2]?sSO2m_t[2]/nTy[2]:0.0,
        nTy[0]?sH2O2m_t[0]/nTy[0]:0.0, nTy[1]?sH2O2m_t[1]/nTy[1]:0.0, nTy[2]?sH2O2m_t[2]/nTy[2]:0.0,
        sGSSGm_t[0]?sGSHm_t[0]/sGSSGm_t[0]:0.0,
        sGSSGm_t[1]?sGSHm_t[1]/sGSSGm_t[1]:0.0,
        sGSSGm_t[2]?sGSHm_t[2]/sGSSGm_t[2]:0.0);

      printf("          roxFTy: MnSOD %9.3e %9.3e %9.3e | Vcat %9.3e %9.3e %9.3e | GPXm %9.3e %9.3e %9.3e | trROS %9.3e %9.3e %9.3e\n",
        nTy[0]?sMnSOD_t[0]/nTy[0]:0.0, nTy[1]?sMnSOD_t[1]/nTy[1]:0.0, nTy[2]?sMnSOD_t[2]/nTy[2]:0.0,
        nTy[0]?sCat_t[0]/nTy[0]:0.0,   nTy[1]?sCat_t[1]/nTy[1]:0.0,   nTy[2]?sCat_t[2]/nTy[2]:0.0,
        nTy[0]?sGPXm_t[0]/nTy[0]:0.0,  nTy[1]?sGPXm_t[1]/nTy[1]:0.0,  nTy[2]?sGPXm_t[2]/nTy[2]:0.0,
        nTy[0]?strROS_t[0]/nTy[0]:0.0, nTy[1]?strROS_t[1]/nTy[1]:0.0, nTy[2]?strROS_t[2]/nTy[2]:0.0);

      printf("          respTy: VNO %9.3e %9.3e %9.3e | VHu %9.3e %9.3e %9.3e | leak %9.3e %9.3e %9.3e | VIDH %9.3e %9.3e %9.3e | VKGDH %9.3e %9.3e %9.3e | VMDH %9.3e %9.3e %9.3e\n",
        nTy[0]?sVNO_t[0]/nTy[0]:0.0,   nTy[1]?sVNO_t[1]/nTy[1]:0.0,   nTy[2]?sVNO_t[2]/nTy[2]:0.0,
        nTy[0]?sVHu_t[0]/nTy[0]:0.0,   nTy[1]?sVHu_t[1]/nTy[1]:0.0,   nTy[2]?sVHu_t[2]/nTy[2]:0.0,
        nTy[0]?sVleak_t[0]/nTy[0]:0.0, nTy[1]?sVleak_t[1]/nTy[1]:0.0, nTy[2]?sVleak_t[2]/nTy[2]:0.0,
        nTy[0]?sVIDH_t[0]/nTy[0]:0.0,  nTy[1]?sVIDH_t[1]/nTy[1]:0.0,  nTy[2]?sVIDH_t[2]/nTy[2]:0.0,
        nTy[0]?sVKGDH_t[0]/nTy[0]:0.0,  nTy[1]?sVKGDH_t[1]/nTy[1]:0.0, nTy[2]?sVKGDH_t[2]/nTy[2]:0.0,
        nTy[0]?sVMDH_t[0]/nTy[0]:0.0,  nTy[1]?sVMDH_t[1]/nTy[1]:0.0,  nTy[2]?sVMDH_t[2]/nTy[2]:0.0) ; 

      printf("          worst : id %5d  psi %7.2f  ca_m %7.1f  pH %6.3f  VNam %8.3f  type %1d\n",
             mn_psi_id, mn_psi, ca_mn*1e6, pH_mn, vnam_mn, ty_mn);

      printf("          chgWRST: VHNe %9.3e VHSDH %9.3e | VHu %9.3e VANT %9.3e leak %9.3e | NCX %9.3e 2Juni %9.3e IMAC %9.3e | net %9.3e\n",
             tVHNe, tVHSDH, tVHu, tVANT, tVleak, tNCX, tJuni, tIMAC,
             -(-tVHNe - tVHSDH + tVHu + tVANT + tVleak + tNCX + tJuni + tIMAC) / mito.Cmito);
      printf("          chgPOP : netH %+.3e\n", snetH/n_mito);
      printf("          redoxS: SO2m %9.3e SO2c %9.3e | H2O2m %9.3e H2O2c %9.3e | GSHc %7.4f GSSGm %7.4f PSSGc %7.4f TRXc %7.4f\n",
             sSO2m/n_mito, sSO2c/n_mito, sH2O2m/n_mito, sH2O2c/n_mito,
             sGSHc/n_mito, sGSSGm/n_mito, sPSSGc/n_mito, sTRXc/n_mito);

      printf("          redoxF: MnSOD %9.3e CuZnSOD %9.3e | trROS %9.3e difH2O2 %9.3e | Vcat %9.3e VTHD %9.3e IMAC %9.3e\n",
             sMnSOD/n_mito, sCuZnSOD/n_mito, strROS/n_mito, sdifH2O2/n_mito,
             sCat/n_mito, sTHD/n_mito, sIMAC/n_mito);

      printf("          energ : ADPm %8.5f Pim %7.3f | VPiC %9.3e VNaH %9.3e VNam %8.3f ATPase %9.3e | ADPc@prod %6.1f ATPmin %6.1f ATPmax %6.1f\n",
             sADPm/n_mito, sPim/n_mito, sVPiC/n_mito, sVNaH/n_mito, sVNam_whole/n_mito,
             sATPase/n_mito, sADPprod/n_mito, atp_min, atp_max);

      printf("          tca   : VCS %.4e VIDH %.4e VKGDH %.4e VMDH %.4e VO2SDH %.4e"
         " | V_NO %.4e dNADH %+.3e (%+.2f%%) | CITmin %.4e VNADPmin %.4e\n",
              sCS/n_mito, sIDH/n_mito, sKGDH/n_mito, sMDH/n_mito, sSDH/n_mito,
              sVNO/n_mito, sdNADH/n_mito, 100.0*sdNADH/sVNO,
              min_CIT, min_VNADP) ;
              
      printf("          pools : ISO %.4e AKG %.4e SCOA %.4e SUCC %.4e FUM %.4e MAL %.4e OAA %.4e | sum %.4f CIT %.4f\n",
             sISO/n_mito, sAKGx/n_mito, sSCOA/n_mito, sSUCC/n_mito,
             sFUM/n_mito, sMAL/n_mito, sOAA/n_mito,
             (sAKGx + sSCOA + sSUCC + sFUM + sMAL + sOAA + sISO*1.45045)/n_mito,
             min_CIT) ;
      
      printf("          kgdhD : VKGa %9.3e %9.3e %9.3e | Dph %6.2f %6.2f %6.2f | Dsub %9.2f %9.2f %9.2f | Dnad %9.2f %9.2f %9.2f | AKG %9.3e %9.3e %9.3e\n",
        nTy[0]?sKGa_t[0]/nTy[0]:0.0,   nTy[1]?sKGa_t[1]/nTy[1]:0.0,   nTy[2]?sKGa_t[2]/nTy[2]:0.0,
        nTy[0]?sKGph_t[0]/nTy[0]:0.0,  nTy[1]?sKGph_t[1]/nTy[1]:0.0,  nTy[2]?sKGph_t[2]/nTy[2]:0.0,
        nTy[0]?sKGsub_t[0]/nTy[0]:0.0, nTy[1]?sKGsub_t[1]/nTy[1]:0.0, nTy[2]?sKGsub_t[2]/nTy[2]:0.0,
        nTy[0]?sKGnad_t[0]/nTy[0]:0.0, nTy[1]?sKGnad_t[1]/nTy[1]:0.0, nTy[2]?sKGnad_t[2]/nTy[2]:0.0,
        nTy[0]?sAKG_t[0]/nTy[0]:0.0,   nTy[1]?sAKG_t[1]/nTy[1]:0.0,   nTy[2]?sAKG_t[2]/nTy[2]:0.0);

      printf("          idhD  : Va   %9.3e %9.3e %9.3e | Vb  %6.2f %6.2f %6.2f | Dnad %9.2f %9.2f %9.2f | Dca  %9.2f %9.2f %9.2f | ISO %9.3e %9.3e %9.3e\n",
        nTy[0]?sVa_t[0]/nTy[0]:0.0,    nTy[1]?sVa_t[1]/nTy[1]:0.0,    nTy[2]?sVa_t[2]/nTy[2]:0.0,
        nTy[0]?sVb_t[0]/nTy[0]:0.0,    nTy[1]?sVb_t[1]/nTy[1]:0.0,    nTy[2]?sVb_t[2]/nTy[2]:0.0,
        nTy[0]?sIDnad_t[0]/nTy[0]:0.0, nTy[1]?sIDnad_t[1]/nTy[1]:0.0, nTy[2]?sIDnad_t[2]/nTy[2]:0.0,
        nTy[0]?sIDca_t[0]/nTy[0]:0.0,  nTy[1]?sIDca_t[1]/nTy[1]:0.0,  nTy[2]?sIDca_t[2]/nTy[2]:0.0,
        nTy[0]?sISO_t[0]/nTy[0]:0.0,   nTy[1]?sISO_t[1]/nTy[1]:0.0,   nTy[2]?sISO_t[2]/nTy[2]:0.0);

      printf("          gsh   : VGRm %9.3e VGPXm %9.3e VGRXm %9.3e VGST %9.3e VPSSGm %9.3e | netGSH %+.3e\n",
             sVGRm/n_mito, sVGPXm/n_mito, sVGRXm/n_mito, sVGST/n_mito, sVPSSGm/n_mito,
             (sVGRm - sVGPXm - sVGRXm + sVGST - sVPSSGm)/n_mito) ;
      
      printf("          consTy: nCRU %4d %4d %4d (tub %4d %4d %4d) | SERCA %9.3e %9.3e %9.3e | PMCA %9.3e %9.3e %9.3e | NaK %9.3e %9.3e %9.3e | tot %9.3e %9.3e %9.3e\n",
        nCRU_t[0], nCRU_t[1], nCRU_t[2], nTub_t[0], nTub_t[1], nTub_t[2],
        nCRU_t[0]?sSERCA_t[0]/nCRU_t[0]:0.0, nCRU_t[1]?sSERCA_t[1]/nCRU_t[1]:0.0, nCRU_t[2]?sSERCA_t[2]/nCRU_t[2]:0.0,
        nCRU_t[0]?sPMCA_t[0]/nCRU_t[0]:0.0,  nCRU_t[1]?sPMCA_t[1]/nCRU_t[1]:0.0,  nCRU_t[2]?sPMCA_t[2]/nCRU_t[2]:0.0,
        nCRU_t[0]?sNAK_t[0]/nCRU_t[0]:0.0,   nCRU_t[1]?sNAK_t[1]/nCRU_t[1]:0.0,   nCRU_t[2]?sNAK_t[2]/nCRU_t[2]:0.0,
        nCRU_t[0]?(sSERCA_t[0]+sPMCA_t[0]+sNAK_t[0])/nCRU_t[0]:0.0,
        nCRU_t[1]?(sSERCA_t[1]+sPMCA_t[1]+sNAK_t[1])/nCRU_t[1]:0.0,
        nCRU_t[2]?(sSERCA_t[2]+sPMCA_t[2]+sNAK_t[2])/nCRU_t[2]:0.0);
      printf("          prodROS: n %4d/%4d | SO2c %9.3e %9.3e (maxNP %9.3e) | H2O2c %9.3e %9.3e | H2O2 p/np %6.3f\n",
        nP, nNP,
        nP  ? sSO2c_p/nP   : 0.0,
        nNP ? sSO2c_np/nNP : 0.0, mxSO2c_np,
        nP  ? sH2O2c_p/nP  : 0.0,
        nNP ? sH2O2c_np/nNP: 0.0,
        (nNP && sH2O2c_np > 0) ? (sH2O2c_p/nP)/(sH2O2c_np/nNP) : 0.0);

      printf("          gshCons: tot %.9e | drift %+.3e (%+.2e %%)\n",
             gsh_tot, gsh_tot - gsh_tot_0, 100.0*(gsh_tot - gsh_tot_0)/gsh_tot_0);
            
      double sJD = 0; for (int id = 0; id < n; ++id) sJD += J_ATP_D[id];
      printf("          atpD  : sumJ %+.3e | DATP %g l_L %g l_T %g\n",
             sJD, mito.DATP, mito.l_L, mito.l_T) ;

      double sJH = 0; for (int id = 0; id < n; ++id) sJH += J_H2O2_D[id];
      printf("          h2o2D : sumJ %+.3e | DH2O2 %g\n", sJH, mito.DH2O2);
      
      for (int k = 0; k < 3; ++k) { acc_cp[k] = acc_J[k] = acc_NCX[k] = 0.0; acc_n[k] = 0; }
      fflush(stdout);
    }
    ++pstep;
  }

  ica_stan = 0.001 * sumica * (1e-15) * 2 * F * 1000 / Cmem //  [pA/pF], cleft space  sumica has vp accounted for 
             + 0.001 * sumica_sl * vs * (1e-15) * 2 * F * 1000 / Cmem //  [pA/pF], SL space
             + 0.001 * sumica_ci * vi * (1e-15) * 2 * F * 1000 / Cmem; //  [pA/pF], cytosol space

  incx_stan = sum_jnaca_sl * 0.001 * vs * (1e-15) * F * 1000 / Cmem
              + sum_jnaca_ci * 0.001 * vi * (1e-15) * F * 1000 / Cmem
              + sum_jnaca_j_flux * 0.001 * (1e-15) * F * 1000 / Cmem; //  [pA/pF]  sum_jnaca_j_flux has vp considered (vp maybe variable)
  icabk_stan = sumjcabk * 0.001 * vs * (1e-15) * 2 * F * 1000 / Cmem
               + sum_j_jcabk * 0.001 * (1e-15) * 2 * F * 1000 / Cmem; //  [pA/pF]
  ipca_stan = sumjslcap * 0.001 * vs * (1e-15) * 2 * F * 1000 / Cmem
              + sum_j_jslcap * 0.001 * (1e-15) * 2 * F * 1000 / Cmem; //  [pA/pF]
}

// Thu 25 Dec 2025 04:18:22 PM CST; comment:
// THis function is no longer used and thus DEPERCATED since 2019
// please use with care!
// this function simulates the transition of RyR in the model/ stochastically .
int CSubcell::bino(double num, double p, int ii)
{
  int res;
  double lambda = num * p;
  if (lambda > 12)
  {
    //Gaussian
    double x1, x2, w;
    do
    {
      x1 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      x2 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      w = x1 * x1 + x2 * x2;
    } while (w >= 1.0);
    w = sqrt((-2.0 * log(w)) / w);
    double y1 = x1 * w;
    //double y2=x2*w;
    res = y1 * sqrt(num * p * (1 - p)) + num * p; // *** ave=num*p , rho^2=num*p*(1-p)
    res = int(res + 0.5); //round
  }
  else if (100 * p < 6.6 + 52 * pow(num, double(-0.5)))
  {
    //Poisson
    double L = exp(-lambda);
    double k = 0;
    double pp = 1;
    do
    {
      k++;
      double u = xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX);
      pp *= u;
    } while (pp >= L);
    res = k - 1;
  }
  else
  {
    //Gaussian
    double x1, x2, w;
    do
    {
      x1 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      x2 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      w = x1 * x1 + x2 * x2;
    } while (w >= 1.0);
    w = sqrt((-2.0 * log(w)) / w);
    double y1 = x1 * w;
    //double y2=x2*w;
    res = y1 * sqrt(num * p * (1 - p)) + num * p; // *** ave=num*p , rho^2=num*p*(1-p)
    res = int(res + 0.5); //round
  }
  if (res < 0)res = 0;

  return res;
}

// Thu 25 Dec 2025 04:18:22 PM CST; comment:
// THis function is no longer used and thus DEPERCATED since 2019
// please use with care!
double CSubcell::calcvp(double mean, double std, double lim1, double lim2, int ii)
{
  double res;
  do {
    //Gaussian
    double x1, x2, w;
    do
    {
      x1 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      x2 = 2.0 * xorshift(&xsx[ii], &xsy[ii], &xsz[ii], &xsw[ii]) / (double)(UINT_MAX) - 1.0;
      w = x1 * x1 + x2 * x2;
    } while (w >= 1.0);
    w = sqrt((-2.0 * log(w)) / w );
    double y1 = x1 * w;
    //double y2 = x2 * w;
    res = y1 * std + mean;
  } while (res < lim1 || res > lim2);
  return res;
}


double CSubcell::compute_avg_ci(void)
{
  double sum = 0;
  #pragma omp parallel for reduction(+: sum) schedule (auto)
  for (int id = 0; id < nn; id++)
    sum += ci[id];
  return (sum / nn);
}
double CSubcell::compute_avg_cs(void)
{
  double sum = 0;
  #pragma omp parallel for reduction(+: sum) schedule (auto)
  for (int id = 0; id < nn; id++)
    sum +=    cs[id];
  return (sum / nn);
}
double CSubcell::compute_avg_cnsr(void)
{
  double sum = 0;
  #pragma omp parallel for reduction(+: sum) schedule (auto)
  for (int id = 0; id < nn; id++)
    sum += cnsr[id];
  return (sum / nn);
}


double CSubcell::compute_avg_cjsr(void)
{
  double sum = 0;
  #pragma omp parallel for reduction(+: sum) schedule (auto)
  for (int id = 0; id < nn; id++)
    sum += cjsr[id];
  return (sum / nn);
}

double CSubcell::compute_avg_cp(void) {
  double sum = 0;
  #pragma omp parallel for reduction(+: sum) schedule (auto)
  for (int id = 0; id < n; id++)
    sum +=  cp[id];  // assuming that vp[id] is identical  // // 11:21:50, Wed, 19-December-2018, By Haibo
  return (sum / n);
}
void CSubcell::setboundary(int bcc)
{
  if (bc > 0) //corner
  {
    Jmaxx[0 + 0 * nx + 0 * nxny] = 0;
    Jmaxx[0 + (ny - 1)*nx + (nz - 1)*nxny] = 0;
    Jmaxx[0 + (ny - 1)*nx + 0 * nxny] = 0;
    Jmaxx[0 + 0 * nx + (nz - 1)*nxny] = 0;
    Jmaxx[(nx - 1) + (ny - 1)*nx + 0 * nxny] = 0;
    Jmaxx[(nx - 1) + 0 * nx + (nz - 1)*nxny] = 0;
    Jmaxx[(nx - 1) + 0 * nx + 0 * nxny] = 0;
    Jmaxx[(nx - 1) + (ny - 1)*nx + (nz - 1)*nxny] = 0;
  }
  if (bc > 1) //edge
  {
    //x fixed
// #ifdef _OPENMP
    #pragma omp parallel for
// #endif
    for (int j = 1; j < ny - 1; j++)
    {
      Jmaxx[0 + j * nx + 0 * nxny] = 0;
      Jmaxx[(nx - 1) + j * nx + 0 * nxny] = 0;
      Jmaxx[0 + j * nx + (nz - 1)*nxny] = 0;
      Jmaxx[(nx - 1) + j * nx + (nz - 1)*nxny] = 0;
    }
    //y fixed
// #ifdef _OPENMP
    #pragma omp parallel for
// #endif
    for (int i = 1; i < (nx - 1); i++)
    {
      Jmaxx[i + 0 * nx + 0 * nxny] = 0;
      Jmaxx[i + (ny - 1)*nx + 0 * nxny] = 0;
      Jmaxx[i + 0 * nx + (nz - 1)*nxny] = 0;
      Jmaxx[i + (ny - 1)*nx + (nz - 1)*nxny] = 0;
    }
#pragma ivdep
#pragma vector always
    for (int k = 1; k < nz - 1; k++)
    {
      Jmaxx[0 + 0 * nx + k * nxny] = 0;
      Jmaxx[0 + (ny - 1)*nx + k * nxny] = 0;
      Jmaxx[(nx - 1) + 0 * nx + k * nxny] = 0;
      Jmaxx[(nx - 1) + (ny - 1)*nx + k * nxny] = 0;
    }
  }
  if (bc > 2) //surface
  {
    //x fixed
// #ifdef _OPENMP
    #pragma omp parallel for
// #endif
    for (int j = 1; j < ny - 1; j++)
    {
#pragma ivdep
#pragma vector always
      for (int k = 1; k < nz - 1; k++)
      {
        Jmaxx[0 + j * nx + k * nxny] = 0;
        Jmaxx[(nx - 1) + j * nx + k * nxny] = 0;
      }
    }
    //y fixed
// #ifdef _OPENMP
    #pragma omp parallel for
// #endif
    for (int i = 1; i < (nx - 1); i++)
    {
#pragma ivdep
#pragma vector always
      for (int k = 1; k < nz - 1; k++)
      {
        Jmaxx[i + 0 * nx + k * nxny] = 0;
        Jmaxx[i + (ny - 1)*nx + k * nxny] = 0;
      }
      //z fixed
#pragma ivdep
#pragma vector always
      for (int j = 1; j < ny - 1; j++)
      {
        Jmaxx[i + j * nx + 0 * nxny] = 0;
        Jmaxx[i + j * nx + (nz - 1)*nxny] = 0;
      }
    }
  }
  if (bc > 3) //corner more
  {
    Jmaxx[1 + 1 * nx + 1 * nxny] = 0;
    Jmaxx[1 + (ny - 2)*nx + (nz - 2)*nxny] = 0;
    Jmaxx[1 + (ny - 2)*nx + 1 * nxny] = 0;
    Jmaxx[1 + 1 * nx + (nz - 2)*nxny] = 0;
    Jmaxx[(nx - 2) + (ny - 2)*nx + 1 * nxny] = 0;
    Jmaxx[(nx - 2) + 1 * nx + (nz - 2)*nxny] = 0;
    Jmaxx[(nx - 2) + 1 * nx + 1 * nxny] = 0;
    Jmaxx[(nx - 2) + (ny - 2)*nx + (nz - 2)*nxny] = 0;
  }


}
void CSubcell::setJmax(double newJmax) {
  Jmax = newJmax;
  for (int id = 0; id < n; id++)Jmaxx[id] = Jmax;
  setboundary(bc);
}
void CSubcell::resetBuffer(void) {
  const double BT = 70.0;
  const double kon = 0.0327;
  const double koff = 0.0196;

  const double konEGTA = 4E-3;
  const double koffEGTA = 2E-3;

#pragma ivdep
#pragma vector always
  for (int id = 0; id < nn; id++)
  {
    cati[id] = kon * ci[id] * BT / (kon * ci[id] + koff);
    //      cats[id]=kon*cs[id]*BT/(kon*cs[id]+koff);
#ifdef ___EGTA
    caEGTAi[id] = konEGTA * ci[id] * BEGTA / (konEGTA * ci[id] + koffEGTA);
    caEGTAs[id] = konEGTA * cs[id] * BEGTA / (konEGTA * cs[id] + koffEGTA);
#endif
  }
}




void CSubcell::set_lateral_Ttubule() {
  int nxny = nx * ny;
  int nxyz = nx * ny * nz;

  int counter = 0;
  for (int id = 0; id < (nxyz); id++) {
    if ((id % nx < layer) || (id % nx > (nx - 1 - layer))) {
      set_Ttubule(id, 1.0); counter++;
    }
    else if ((((id % nxny - id % nx) / nx) < layer) || (((id % nxny - id % nx) / nx) > (ny - 1 - layer))) {
      set_Ttubule(id, 1.0); counter++;
    }
    else if ((((id - id % nxny) / nxny) < layer) || (((id - id % nxny) / nxny) > (nz - 1 - layer))) {
      set_Ttubule(id, 1.0); counter++;
    }
    else set_Ttubule(id, 0.0);
  }

  NUM_Ttubule = counter;


  for (int id = 0; id < (nxyz); id++) {
    if ( tubule_flag[id] == 1.0)
      tubule_ID_vec.push_back(id);
  }

}



void CSubcell::set_CRU_type() {


  for (int k = 0; k < nz; ++k)
    for (int i = 0; i < ny; ++i)
    {
      for (int j = 0; j < nx; ++j)
      {
        int id = j + i * nx + k * nx * ny;
        // out_ci << tubule_flag[id] << "\t";

        int type = 0;

        if (j == 0 or j == nx - 1 or  i == 0 or i == ny - 1 or k == 0 or k == nz - 1 )
          type = 2;
        else if (j == 1 or  j == nx - 2 or i == 1 or i == ny - 2 or k == 1 or k == nz - 2)
          type = 1;

        CRU_type[id] = type;
      }

    }
}

void CSubcell::assign_mito() {
    for (int k = 0; k < nz; ++k)
      for (int i = 0; i < ny; ++i)
      {
        for (int j = 0; j < nx; ++j)
        {
          int id = j + i * nx + k * nx * ny;
          // out_ci << tubule_flag[id] << "\t";

          int mx = j / nxover_nxmito ;
          int my = i / nyover_nymito ;
          int mz = k / nzover_nzmito ;
          int id_mito = mx + my * nx_mito + mz * nx_mito * ny_mito;
          CRU_mito_assignment[id] = id_mito;
        }
      }
}

void CSubcell::assign_producer_CRU() {
    for (int k = 0; k < nz_mito; ++ k) 
      for (int i = 0; i < ny_mito; ++ i) 
      {
        for (int j = 0; j < nx_mito; ++ j)
        {
        int mx = j ; 
        int my = i ; 
        int mz = k ; 
        int id_mito = mx + my * nx_mito + mz * nx_mito * ny_mito ; 
        int producer_id = mx * nxover_nxmito + my * nyover_nymito * nx + mz * nzover_nzmito * nx * ny ;
        CRU_producer_status[id_mito] = producer_id ; 
        ATP_impair[id_mito] = ATP_impair_on && ((mx + my + mz) % 2 == 0);
        impair_status_map[producer_id] = ATP_impair[id_mito] ? 2 : 1 ;
        double u = fmod(id_mito * 0.6180339887, 1.0);   // low-discrepancy, deterministic
        mcu_cleft_frac[id_mito] = (u < MCU_alpha) ? 1.0 : 0.0;
        mcu_subsl_frac[id_mito] = (u >= MCU_alpha && u < MCU_alpha + MCU_beta) ? 1.0 : 0.0;
        }
    }
}

void CSubcell::output_Ttubule_map() {

  ofstream out_ci("Ttubule_map.vtk");

  if (tubule_flag == NULL) {
    std::cerr << "tubule_flag==NULL" << std::endl;
    std::exit(0);
  }
  out_ci <<  "# vtk DataFile Version 3.0" << std::endl;
  out_ci <<  "vtk output"  << std::endl;
  out_ci <<  "ASCII"  << std::endl;
  out_ci <<  "DATASET STRUCTURED_POINTS"  << std::endl;
  out_ci <<  "DIMENSIONS " << nx << " " << ny << " " << nz   << std::endl;
  out_ci <<  "SPACING 1 1 1"  << std::endl;
  out_ci <<  "ORIGIN 0 0 0"  << std::endl;
  out_ci <<  "POINT_DATA " <<  nx*ny*nz << std::endl;
  out_ci <<  "SCALARS HumanAtrium float 1"  << std::endl;
  out_ci <<  "LOOKUP_TABLE default"   << std::endl;

  for (int k = 0; k < nz; ++k)
    for (int i = 0; i < ny; ++i)
    {
      for (int j = 0; j < nx; ++j)
      {
        int id = j + i * nx + k * nx * ny;
        out_ci << tubule_flag[id] << "\t";
      }
      out_ci << std::endl;

    }
  out_ci.close();

}



