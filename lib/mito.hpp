#pragma once 
#include <array>
#include <vector> 
#include <cmath>
#include <utility>
//#include "subcell.hpp"
//#include "SAN_elecphysio.hpp"
//SAN_elecphysio Cell ;
class Mito {
public:
    struct MitoSVs {
        double ca_mito ; //1 mito calcium
        double ADP_mito ; //2 mito ADP
        double psi_mito ; //3 mito membrane potential 
        double NADH_mito ;  //4 mito NADH
        double H_mito ; //5 mito H+
        double Pi_mito ; //6 mito inorganic phosphate
        double ISO ; //7 isocitrate 
        double AKG ;  //8 alpha ketoglutarate
        double SCOA ; //9 Succinyl CoA
        double SUCC ; //10 Succinate
        double FUM ; //11 Fumarate
        double MAL ; //12 Malate
        double OAA ; //13 Oxaloacetate
        double NADPH_mito ; //14 mito NADPH
        double SO2_mito ; //15 Mito superoxide (ROS 1) 
        double SO2_cyto ; //16 Cyto superoxide (ROS 1)
        double H2O2_mito ; //17 Mito hydrogen peroxide (ROS 2)  
        double H2O2_cyto ; //18 Cyto hydrogen peroxide (ROS 2) 
        double GSH_mito  ; //19 Mito glutathione
        double GSH_cyto ; //20 Cyto glutathione
        double GSSG_mito ; //21 Mito oxidized glutathione/glutathione disulfide 
        double GSSG_cyto ; //22 Cyto oxidized glutathione/glutathione disulfide 
        double TRXSH2_mito ; //23 Mito Thioredoxin 
        double TRXSH2_cyto ; //24 Cyto Thioredoxin 
        double PSSG_mito ; //25 Mito S-glutathionylated protein
        double PSSG_cyto ; //26 Cyto S-glutathionylated protein
        double ADP_cyto ; //27 Dynamic cyto ADP
        //Mito ATP is algebraically bound to ADP as Cm - ADP_mito in K_C Model 
    };
    static MitoSVs read_settled_state(const char* path) ; //static load in from IC file

    //Tunable parameter for mito Ca, energetics, or redox - the parameters here were specifically modified from Lu & Morotti, 2022 
    double Conc_NHE = 0.00785 * 10 ; // Originally 0.00785, tuned to compensate for changes in mito psi and pH with cleft Ca input 
    double TCA_scale = 2.05 ; // fluxes for all TCA steps multiplied 2x , must be declared before TCA flux constants
    double EtGRm = 0.0009 * 3.26 ; //2.75 ; // scaled up to offset glutathione collapse at SANC pacing frequency (~9.4 Hz)
    double Pi_cyto = 6.0 ; // Also scaled up to offset NADH collapse with cleft input at SANC rate
    double RT_F = 26.70818; //
    //MCU formulation swapped from Cortassa 2006 to Williams et al. (2011) - MCU only , implemented in Song et al. (2019), Km and VNX adjusted * 4 
    double Km_uni = 19.0 / 4 ; // Song/Williams published 19 mM, affinity increased since their cleft Ca was much larger than ours 
    double ca_mito_buffer = 0.01 ; //Song original 
    double RTzF = (8.315 * 308) / (96.5 * 2); //z for Ca of +2  
    double po_mito = 0.9 ; //MCU open probability 
    int N_mcu = 200; //Number of MCUs per mito 
    double gMCU_max = 8.1 ;//* 0.1 ;

    //Song NCX Parameters 
    double vNCX_max = 0.0035e-3 * 4.0 ; //Song published at 0.0035, scaled along with MCU Km
    double mito_v0 = 91 ; //mV
    double KNa = 9.4 ; //mM  
    double KCa = 3.75e-4 ; //mM
    double b = 0.25 ; 
    double mNCX_coop = 3 ; //NCX cooperativity for Nai
    double na_mNCX = 10.0 ; //mM Na in mito, static at 10 
    double V_Nai = 7.7 ; // VNaH , K-C original 

    // ATP DIFFUSION 
    //double DATP = 0.01; //Value that yield most heterogeneity (~13 uM difference across CRU grid at 24:1 CRU:mito ratio)
    //static cons//Mito formulas
    //scaling factors 
    double DATP = 0.25 ; ////diffusion coefficient for ATP (Song)
    double l_L= 1.84 ; //longitudinal (x) length constant, um (Song), delta_x
    double l_T = 0.9 ; //transverse (y,z) length constant, um (Song), delta_y
    //ROS (H2O2) DIFFUSION 
    double DH2O2 = 1.2 ; //um^2/ms

    //Constants Adapted from Morotti & Lu (2022), some were tuned relative to original Kembro-Cortassa values 
    double Mg_mito = 0.4 ; //Mito Mg
    double H_cyto = 1.0e-4 ; //Cyto H+
    double Mg_cyto = 1.0 ; //cyto Mg clamped at 1 mM 
    double CNADP_mito = 0.1 ; //total mito NADP pool
    double TAN_cyto = 1.010 ; //Total nucleotide content in cyto - mM
    double TAN_mito = 1.5 ; // Total nucloetide content in mito - mM

    //double ca_mito_buffer = 3.0e-4 ; //Mito Ca buffered in ODE for Ca_mito - K-C original commented out, using 0.01 from Song
    double Cmito = 1.812e-3 ; //denominator for mito psi derivative (mM/mV)
   // double delta_ca_mito = 3.0e-4 ; //Mito ca derivative prefactor
    double beta_H_mito = 1.0e-5 ; //Mito H+ derivative prefactor 
    
    //Enzmye concentrations 
    double Rho_REN = 0.158 ; //complex I, Kembro published 0.2  ANTHONY TUNED 12-4-26
    double Rho_SDH = 0.017 ; // * 1.5 ; //Complex II, Kembro published 0.017
    double Rho_F1 = 5.0 ; //ATP synthase , Kembro published 0.02 
    double Vm_ANT = 3.15 ; //Max ANT flux 
    double gh = 2e-6 ; //Proton leak, Kembro published 3e-8 
    double Vm_PiC = 4.9 * 2; // Stage 2 ANTHONY TUNED 12-4-26
    //double Conc_NHE = 0.00785 ; //Stage 2 - Original KC, replaced at top of header
    double kresf = 5.765e13 ; // 
    double KeqF1 = 1.71e6 ; //
    double E_THD_T = 1.1875e-5 ; //THD 
    //Succinyl CoA Lyase 
    double Kf_SL = 0.028 ; 
    double KS_Leq = 3.115 ;
    //SDH Oxaloacetate inhibtion
    double Ki_OAA_SDH = 0.15 ; //mM, OAA inhibition of complex II
    //speciation constants 
    double Ka_ATP = 3.31e-7;
    double Ka_ADP = 4.17e-7;
    double Ka_Pi = 1.78e-7 ; 
    double Ka_SUC = 6.3e-6 ;
    double KMg_ATP = 6.46e-5 ; 
    double KMg_ADP = 5.62e-4 ; 
    double Ka_H2O = 1.0e-14;
    //TCA Substrates fixed
    double acCoA = 1.0 ; //Acetyl CoA
    double GLU = 30.0; //Glutamate 
    //TCA Enzyme Activities
    double KCS   = 7.841e-6 * 30  * TCA_scale;
    double kfACO = 3.896e-6 * 30  * TCA_scale;
    double kfidh = 0.0264   * 450 * TCA_scale;
    double kfKG  = 0.000883 * 15  * TCA_scale;
    double kfFH  = 0.000415 * 20  * TCA_scale;
    double kfMDH = 0.00621  * 20  * TCA_scale;
    double kfAAT = 0.00107  * 20  * TCA_scale;
    //IDH/KGDH/MDH Regulation
    double KaidADP = 6.2e-1; 
    double KaidCa = 5.0e-4; //Kd for isocitrate dehydrogenase - ORIGINAL
    double KkgCa = 1.5e-4; //Kd for AKG dehydrogenase - ORIGINAL
    //double KkgCa = 6.0e-4 ; //Tuning
    //double KaidCa = 2.0e-3; //Tuning 
    double kh_1 = 1e-5;
    double kh_2 = 9e-4;
    double kh_1a = 4e-5;
    double kh_2a = 7e-5;
    double khm1 = 1.131e-5;
    double khm2 = 2.67e1;
    double khm3 = 6.68e-9;
    double khm4 = 5.62e-6;
    double kmoff = 3.99e-2;
    //Redox Shunt and Enzymes 
    double shunt = 0.008;
    //double EtCuZnSOD = 2.4e-4; // Original
    double EtMnSOD = 3e-4; //Original
    double EtCuZnSOD = 2.4e-3 ; //Tuned 
    //double EtMnSOD = 3e-3; //Tuned
    double Etxrm = 0.00035;
    double Etxr = 0.00035;
    double EoTxPXm = 0.003;
    double Etcat = 1e-6;
    double EtGPX = 5e-5;
    double EtGR = 9e-4;
    //double EtGRm = 9e-4; - Original KC, replaced at top of header
    double EtGPXm = 1.0e-4;   // 10e-5 in Morotti code 
    double EoTxPX = 0.1;
    //Gluathione / glutaredoxin 
    double kgrxm = 3.6e-4;
    double kgrx = 3.6e-4;
    double KeqGRX = 1.37e-3;
    double GrxT = 0.002;
    double PSSGT = 0.001;
    double kcatPSH = 0.64;
    double EtPSH = 0.8e-3;
    double kmGSH = 0.75;
    double kactH2O2 = 1e-3;
    double KmGrx = 0.01;
    double KmPSSG = 0.0005;
    double kGR = 2.5e-3;
    double Gt = 6.0;
    double c_VGST = 1.5e-8;
    //Thiredoxin (TrX / perixiredoxin 
    double Phi1Trx = 3.83;
    double Phi2Trx = 1.85;
    double TrxTm = 0.025;
    double TrxT = 0.05;
    double kcXR = 22.75e-3;
    double KMTrxSS = 0.035;
    //Hydrogen Peroxide Handling, NADPH
    double c_difH2O2 = 2.0e-4;
    double kcat_catalase = 1.7e1;  
    double NADPHc = 7.5e-2;
    double KMnadph = 0.015;
    //compartment volumes
    double V_mito_KC = 5.17e-6 ; //Mito volume 
    double V_cyto = 2.06e-5 ; //Extra mito volume from K-C
    double zFvmyo = 2.0 * 96.5 * 18.0 ; //z of 2 for Ca, V_mito to compare to our mito volume, 18 from Song
    double V_mito_over_V_cyto = 0.251 ;  // K-C: 5.17e-6/2.06e-5. Overwritten in CSubcell::init(
    double V_mito_over_V_cyto_redox = 0.251 ;   // stand-in; no ROS diffusion field yet
    //IMAC 
    double IMAC_base = 1.0e-3 ; //ungated baseline 
    double IMAC_max = 1.0e4 ; //superoxide gated amplitude
    double IMAC_KSO2  = 1.0e-2 ; //mM, superoxide gate, Kd 
    double IMAC_gbase = 3.5e-8 ; //Voltage-indendent conductance
    double IMAC_gmax = 3.9085e-6 ; //Voltage-dependent conductance 
    double IMAC_kv = 7.0e-2 ; //mV^-1,  voltage gate steepness
    double IMAC_v0 = 4.0 ; //mV, voltage gate midpoint offset 

    //Constructor 
    Mito() {} //Empty for now 

    //Compute MCU Flux 
    double update_MCU(double ca_space, double psi_mito, double ca_mito) const{
    double ECa_m = RTzF * log(ca_space/ca_mito) ;
    double iMCU = (gMCU_max / (1 + (Km_uni/ca_space))) *  (psi_mito + ECa_m); 
    double J_uni = po_mito * N_mcu * (iMCU/zFvmyo) * 1e-3; // Original
    return J_uni ;
    }

    //Compute mito NCX Flux 
    double update_NCX_mito(double cai, double psi_mito, double ca_mito) const{
    double V2FRT_dsi = 2 * (psi_mito - mito_v0) / RT_F ; 
    double j_mNCX = vNCX_max * exp(b * V2FRT_dsi) * exp(log(ca_mito/cai)) / (pow(1 + KNa / na_mNCX,mNCX_coop) * (1 + KCa / ca_mito)) ; 
    return j_mNCX ;
    };

    //Store all fluxes needed for ODEs 
    struct MitoFluxes {
        // Ca
        double J_uni, V_mNCX;
        // ETC / H+
        double VH_Ne, VH_SDH, VHu, Vh_leak, VANT, V_ATPase, V_IMAC, VNaH, VPiC, V_NO, VNam;
        // TCA
        double VCS, VACO, VIDH, VIDH_NADP, VKGDH, VSL, VO2_SDH, VFH, VMDH, VAAT;
        double VKGa, KG_Dph, KG_Dsub, KG_Dnad, Va, Vb, ID_Dnad, ID_Dca ;
        // Redox
        double VMnSOD, VCuZnSOD, vtrROS, VdifH2O2, Vcat, VTHD;
        double VGPX, VGPXm, VGR, VGRm, VGRX, VGRXm, VGST, VPSSGi, VPSSGm;
        double VTxR, VTxRm, VTxPX, VTxPXm;
    };

    struct MitoInputs { double ATP_cyto; double J_uni; double j_mNCX; };

    //Compute mito fluxes, initially this function was one umbrella flux function for mito and cyto specific computations, split separately for per-CRU ROS Scavenging, Anthony 12-20-26, 7:12 PM
    void update_mito_fluxes(const MitoSVs& y, const MitoInputs& in, MitoFluxes& f) const {
        double ATP_cyto = TAN_cyto - y.ADP_cyto ; 
        double ATP4_cyto = ATP_cyto / (1.0 + (H_cyto/1000) / Ka_ATP + (Mg_cyto/1000)/KMg_ATP) ; 
        double ADP3_cyto = y.ADP_cyto / (1.0 + (H_cyto/1000) / Ka_ADP + (Mg_cyto/1000)/KMg_ADP) ;
        //ATP, ADP, H+
        double ATP_mito = TAN_mito - y.ADP_mito ; 
        double NAD_mito = 1 - y.NADH_mito ;
        //Speciation 
        double H_mito_1000 = y.H_mito / 1000 ;
        double Mg_1000 = Mg_mito/1000 ; 
        double ATP4 = ATP_mito / (1 + H_mito_1000 / Ka_ATP + Mg_1000 / KMg_ATP) ; 
        double ATPMg = ATP4 * Mg_1000 / KMg_ATP ; 
        double HATP = ATP4 * H_mito_1000 / Ka_ATP ; 
        double ADP3 = y.ADP_mito / (1 + H_mito_1000 / Ka_ADP + Mg_1000 / KMg_ADP) ; 
        double ADP_Mg = ADP3 * Mg_1000 / KMg_ADP ; 
        double HADP = ADP3 * H_mito_1000 / Ka_ADP ; 
        double H2Pi = y.Pi_mito / (1 + Ka_Pi / H_mito_1000) ;
        double polyATP = 1.0 + H_mito_1000 / Ka_ATP + Mg_1000 / KMg_ATP ; 
        double polyADP = 1.0 + H_mito_1000 / Ka_ADP + Mg_1000 / KMg_ADP;
        double polyPi = 1 + H_mito_1000 / Ka_Pi ; 
        double polyH2O = 1 + H_mito_1000 / Ka_H2O ; 
        double SUC_poly = 1 + H_mito_1000 / Ka_SUC ;
        //Equations - Compute fluxes 
        //Proton motive force 
        double DpH = -log10(H_cyto) + log10(y.H_mito) ; 
        double V4 = -2.303 * RT_F * DpH + y.psi_mito ; 
        //Oxidative Phosphorylation Rate equations 
        //NADH/NAD fluxes 
        double VAREN = 1.35e18 * sqrt(y.NADH_mito/NAD_mito) ;
        double VNO_den = 1 / ((exp(3.0e2/RT_F) + 2.077e-18 * exp(3.0e2/RT_F) * VAREN) + (1.728e-9 + 1.059e-26 * VAREN)*exp(5.1/RT_F*V4)) ; 
        double VH_Ne = 6 * Rho_REN * (6.394e-13 * VAREN - (6.394e-13 + 1.762e-16) * exp(5.1/RT_F * V4)) * VNO_den ; 
        double V_NO = 0.5 * Rho_REN * ((6.394e-13 + 2.656e-22 * exp(3.0e2/RT_F) + 8.632e-30 * exp(5.1/RT_F * V4)) * VAREN - 6.394e-13*exp(5.1/RT_F * V4)) * VNO_den; // VO2
        //SDH Fluxes 
        double kresf_app = kresf / SUC_poly ;
        double VARSDH = RT_F * (log(kresf_app * sqrt(y.SUCC / y.FUM))) ;
        double VHSDH_den = Rho_SDH / ((1 + 2.077e-18 * exp(VARSDH / RT_F))*exp(2.0e2 / RT_F) + (1.728e-9 + 1.059e-26 * exp(VARSDH / RT_F)) * exp(3.4/RT_F * V4)) / (1 + y.OAA / Ki_OAA_SDH) ; //Ki_OAA_SDH is written as 1.5e-1 in Stefano's code 
        double VH_SDH = 4 * (6.394e-13 * exp(VARSDH / RT_F) - (6.394e-13 + 1.762e-16) * exp(3.4/RT_F * V4)) * VHSDH_den ; 
        double VO2_SDH = 5.0e-1 * ((6.394e-13 + 2.656e-22 * exp(2.0e2 / RT_F)) * exp(VARSDH / RT_F) - (6.394e-13 - 8.632e-30 * exp(VARSDH / RT_F)) * exp(3.4 / RT_F * V4)) *VHSDH_den ;
        //ATPase 
        double K_ATPase_app = KeqF1 * H_mito_1000 * polyATP * polyH2O / (polyADP * polyPi) ;
        double V_AF1 = K_ATPase_app / y.Pi_mito * (ATPMg / (ADP3 + HADP)) ; 
        double VHu_den = -Rho_F1 / (exp(1.5e2/RT_F) + 1.346e-4 * exp(1.5e2/RT_F) * V_AF1 + (7.739e-7 + 6.65e-15 * V_AF1) * exp(3 / RT_F * V4)) ;
        double V_ATPase = ((1.656e-6 + 9.651e-17 * exp(1.5e2 / RT_F) - 4.585E-17 * exp(3 / RT_F * V4)) * V_AF1 - 1.656e-8 * exp(3 / RT_F * V4)) * VHu_den;
        double VHu = (3.0e2 * 1.656e-8 + 3.0e2 * 1.656e-8 * V_AF1 - 3 * (1.656e-8 + 3.373e-10) * exp(3 / RT_F * V4)) * VHu_den;
        //ANT 
        double VANT = Vm_ANT * (1 - (ATP4_cyto * ADP3) / (ADP3_cyto * ATP4)) * exp(-y.psi_mito / RT_F) / ((1 + ATP4_cyto / (ADP3_cyto) * exp(-1.8721e-2 * y.psi_mito)) * (1 + ADP3 / (ATP4))) ; 
        //H Leak
        double Vh_leak = gh * V4 ; 
        //TCA Cycle 
        double VCS = (KCS * 4.0e-1 * acCoA / (1.26e-2 + acCoA)) * y.OAA / (y.OAA + 6.4e-4) ; //
        double VACO = kfACO * (1.3 - y.AKG - y.SCOA - y.SUCC - y.FUM - y.MAL- y.OAA - y.ISO * 1.45045) ; //

        // double Va = 1/ ((1 + ADP3 / KaidADP) * (1 + y.ca_mito/ KaidCa)) ; 
        // double Vi = 1 + y.NADH_mito / 1.9e-1 ; 
        // double Vb = 1 + y.H_mito / kh_1 + kh_2 / y.H_mito ; 
        // double VIDH = kfidh * 1.09e-1 / (Vb + 9.23e-1 / NAD_mito * Vi + (pow(1.52 / y.ISO,2)) * Va * (1 + 9.23e-1 / NAD_mito * Vi)) ; 
        //Rewrote IDH and KGDH blocks to expose terms in Ca2+ sensitive flux equations. Anthony 12-21-2026 - 11:15AM
        double Va      = 1 / ((1 + ADP3 / KaidADP) * (1 + y.ca_mito / KaidCa)) ;
        double Vi      = 1 + y.NADH_mito / 1.9e-1 ;
        double Vb      = 1 + y.H_mito / kh_1 + kh_2 / y.H_mito ;
        double ID_Dnad = 9.23e-1 / NAD_mito * Vi ;
        double ID_Dca  = pow(1.52 / y.ISO, 2) * Va * (1 + ID_Dnad) ;
        double VIDH    = kfidh * 1.09e-1 / (Vb + ID_Dnad + ID_Dca) ;

        // double VKGa = 1 / ((1 + 1.2987e1) * (1 + y.ca_mito / KkgCa)) ; 
        // double VKGDH = kfKG * 5e-1 / (1.0 + y.H_mito / kh_1a + kh_2a / y.H_mito + VKGa * pow(3.0e1 / y.AKG, 1.2) + VKGa * (3.87e1 / NAD_mito)) ; 
        
        double VKGa    = 1 / ((1 + 1.2987e1) * (1 + y.ca_mito / KkgCa)) ;
        double KG_Dph  = 1.0 + y.H_mito / kh_1a + kh_2a / y.H_mito ;
        double KG_Dsub = VKGa * pow(3.0e1 / y.AKG, 1.2) ;
        double KG_Dnad = VKGa * (3.87e1 / NAD_mito) ;
        double VKGDH   = kfKG * 5e-1 / (KG_Dph + KG_Dsub + KG_Dnad) ;

        double KSLeq_app = KS_Leq * SUC_poly * polyATP / (polyADP * polyPi) ; 
        double VSL = Kf_SL * (y.SCOA * y.Pi_mito * y.ADP_mito - y.SUCC * (ATP4 + HATP) * 2.0e-2 / KSLeq_app) ; 

        double VFH = kfFH * (y.FUM - y.MAL / 1) ; 

        double V26 = pow(1 / (1 + khm3 / y.H_mito + khm3 * khm4 / pow(y.H_mito,2)),2) ; 
        double V27 = 1 / (1 + y.H_mito / khm1 + pow(y.H_mito, 2) / (khm1 * khm2)) + kmoff ;
        double VMDH = kfMDH * V26 * V27 * 1.54e-1 / (1 + 1.493 / y.MAL * (1 + y.OAA / 3.1e-2) + 2.244e-1 / NAD_mito + 1.493 / y.MAL * (1 + y.OAA / 3.1e-2) * 2.244e-1 / NAD_mito) ; 

        double VAAT = 1.5e-6 * 6.6 * GLU * y.OAA / (1.5e-6 * 6.6 / kfAAT + y.AKG) ; 
        //Na/H exchanger
        double VNam = -2 / ca_mito_buffer * y.ca_mito - y.ADP_mito - Cmito * y.psi_mito - y.H_mito / beta_H_mito + y.Pi_mito + 1.01e1 ;
        double VBeta1p = (1.6e-1 * 2.4e1 * H_cyto) / (1.585e-4 * 2.4e1 + 2.4e1 * H_cyto + 1.585e-4 * V_Nai) ;
        double VBeta1n = (9.39e-2 * 2.4e1 * y.H_mito) / (1.585e-4 * 2.4e1 + 2.4e1 * y.H_mito + 1.585e-4 * VNam);
        double VBeta2p = (2.52e-2 * 1.585e-4 * VNam) / (1.585e-4 * 2.4e1 + 2.4e1 *y.H_mito + 1.585e-4 * VNam) ;
        double VBeta2n = (4.29e-2 * 1.585e-4 * V_Nai) / (1.585e-4 * 2.4e1 + 2.4e1 * H_cyto + 1.585e-4 * V_Nai) ;
        double VpHm = -log10(y.H_mito) + 3;
        double VNaH = Conc_NHE * (((VBeta1p * VBeta2p) - (VBeta1n * VBeta2n)) / (VBeta1p + VBeta1n + VBeta2p + VBeta2n)) / (1 + pow(10, 3 * (VpHm - 8.52))) ; 
        //Phosphate Carrier 
        double VPiC = Vm_PiC / 60000 * (9.0e1 * Pi_cyto * 1.0e-8 / y.H_mito / (1.106e1 * 4.084e-5) - 9.0e1 * H2Pi * 1.0e-4 / (1.106e1 * 4.084e-5)) / (1 + Pi_cyto / 1.106e1 + 
                    1.0e-8 / y.H_mito / 4.084e-5 + Pi_cyto * 1.0e-8 / y.H_mito / (1.106e1 * 4.084e-5) + H2Pi / 1.106e1 + 1.0e-4 / 4.084e-5 + H2Pi * 1.0e-4 / (1.106e1 * 4.084e-5)) ;
        //NADH Production from TCA Cycle (Parallel IDH) - 97% of NADH production
        double VNADP_mito = CNADP_mito - y.NADPH_mito ;
        double VdenID_NADP = (1 + y.H_mito / 5.0e-1) * (1 + y.ISO / 3.9e-3 + VNADP_mito / 6.7e-3 * (1 + 2.0e-6 / VNADP_mito) + y.AKG / 5.1e-1 + y.NADPH_mito / 1.2e-2 + y.ISO / 3.9e-3 * VNADP_mito / 6.7e-3 * 
                            (1 + 2.0e-6 / VNADP_mito) + y.AKG / 5.1e-1 * y.NADPH_mito / 1.2e-2 + y.ISO / 3.9e-3 * y.NADPH_mito / 1.2e-2 + y.AKG / 5.1e-1 * VNADP_mito / 6.7e-3 * (1 + 2.0e-6 / VNADP_mito)) ; 
        double VIDH_NADP = (8.72e-5 * y.ISO / 3.9e-3 * VNADP_mito / 6.7e-3 * (1 + 2.0e-6 / VNADP_mito) - 5.45e-6 * y.AKG / 5.1e-1 * y.NADPH_mito / 1.2e-2) / VdenID_NADP ; 
        //THD Enzyme Complex (~3% of NADH Production) 
        double VDNADP = exp(3.7441e-3 * V4) ;
        double VDNAD = exp(1 - 3.7441e-3 * V4) ; 
        double VTHDen = 1 + y.NADH_mito / 1.0e-2 + NAD_mito / 1.25e-1 + VNADP_mito / 1.7e-2 + y.NADPH_mito / 2.0e-2 + y.NADH_mito / 1.0e-2 * VNADP_mito / 1.7e-2 * VDNADP + y.NADPH_mito / 2.0e-2 * y.NADH_mito / 1.0e-2 *
                        VDNAD + NAD_mito / 1.25e-1 * VNADP_mito / 1.7e-2 * VDNADP * VDNAD + y.NADH_mito / 1.0e-2 * y.NADPH_mito / 2.0e-2 ; 
        double VTHD = (E_THD_T * 1.174737 * y.NADH_mito / 1.0e-2 * VNADP_mito / 1.7e-2 * VDNADP - E_THD_T * 10 * NAD_mito / 1.25e-1 * y.NADPH_mito / 2.0e-2 * VDNAD) / VTHDen ;
        //Superoxide Dismutase 
        //Superoxide to H2O2 mito 
        double VMnSOD = 2 * 1.2e3 * 2.5e-4 * (1.2e3 + 2.4e1 * (1 + y.H2O2_mito / 5.0e-1)) * EtMnSOD * y.SO2_mito / (2.5e-4 * (2 * 1.2e3 + 2.4e1 * (1 + y.H2O2_mito / 5.0e-1)) + 1.2e3 * 2.4e1 * (1 + y.H2O2_mito / 5.0e-1) * y.SO2_mito) ; 
        //Superoxide to H2o2 cyto
        //double VCuZnSOD = 2 * 1.2e3 * 2.5e-4 * (1.2e3 + 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1)) * EtCuZnSOD * y.SO2_cyto / (2.5e-4 * (2 * 1.2e3 + 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1)) + 1.2e3 * 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1) * y.SO2_cyto) ; 
        //Glutathione System (Gpx)
        double VGPXm = EtGPXm * y.H2O2_mito * y.GSH_mito / (5.0e-3 * y.GSH_mito +7.5e-1 * y.H2O2_mito) ; 
        //double VGPX = EtGPX * y.H2O2_cyto * y.GSH_cyto / (5.0e-3 * y.GSH_cyto +7.5e-1 * y.H2O2_cyto) ; 
        double VGRm = kGR * EtGRm / (1 + 6.0e-2 / y.GSSG_mito + 1.5e-2 / y.NADPH_mito + 6.0e-2 / y.GSSG_mito * 1.5e-2 / y.NADPH_mito) ; 
        //double VGSS = 5.0e-1 * (Gt - y.GSH_mito - y.GSH_cyto - 2 *y.GSSG_mito - y.PSSG_mito - y.PSSG_cyto) ; DEPRECATED Cyto GSSG made an SV - Anthony 12-19-26, 10:33 PM
        //double VGR = kGR * EtGR / (1 + 6.0e-2 / y.GSSG_cyto + 1.5e-2 / NADPHc + 6.0e-2 / y.GSSG_cyto * 1.5e-2 / NADPHc) ; //VGSS replaced with y.GSSG_cyto
        //Glutaredoxin System (Grx)
        double VGRXm = kgrxm * KeqGRX * pow(y.GSH_mito,2) * GrxT * y.PSSG_mito / ( (y.GSSG_mito + KeqGRX * pow(y.GSH_mito,2)) * (KeqGRX * pow(y.GSH_mito,2) * GrxT / (y.GSSG_mito + KeqGRX * pow(y.GSH_mito,2)) + KmGrx) * (y.PSSG_mito + KmPSSG) );
        //double VGRX = kgrx * KeqGRX * pow(y.GSH_cyto,2) * GrxT * y.PSSG_cyto / ( (y.GSSG_cyto + KeqGRX * pow(y.GSH_cyto,2)) * (KeqGRX * pow(y.GSH_cyto,2) * GrxT / (y.GSSG_cyto + KeqGRX * pow(y.GSH_cyto,2)) + KmGrx) * (y.PSSG_cyto + KmPSSG) ); //VGSS replaced with y.GSSG_cyto
        double VPSSGm = kcatPSH * EtPSH * (PSSGT - y.PSSG_mito) / (1 + (kmGSH / y.GSH_mito) / (1 + y.H2O2_mito / kactH2O2)) ; 
        //double VPSSGi = kcatPSH * EtPSH * (PSSGT - y.PSSG_cyto) / (1 + (kmGSH / y.GSH_cyto) / (1 + y.H2O2_cyto / kactH2O2)) ; 
        //GSH Transport 
        double VGST = c_VGST * (y.GSH_cyto - y.GSH_mito) / (y.GSH_cyto + 2.6) ; 
        //Thioredoxin System (Trx) 
        double TrxSSm = TrxTm - y.TRXSH2_mito ; 
        //double TrxSS = TrxT - y.TRXSH2_cyto ; 
        double VTxPXm = EoTxPXm * y.H2O2_mito * y.TRXSH2_mito / (Phi2Trx *y.TRXSH2_mito + Phi1Trx *y.H2O2_mito) ; 
        //double VTxPX = EoTxPX * y.H2O2_cyto * y.TRXSH2_cyto / (Phi2Trx *y.TRXSH2_cyto + Phi1Trx *y.H2O2_cyto) ; 
        double VTxRm = Etxrm * kcXR / (1 + KMTrxSS / TrxSSm + KMnadph / y.NADPH_mito + KMTrxSS/TrxSSm * KMnadph / y.NADPH_mito) ; 
        //double VTxR = Etxr * kcXR / (1 + KMTrxSS / TrxSS + KMnadph / NADPHc + KMTrxSS/TrxSS * KMnadph / NADPHc) ; 
        //Extra-matrix catalase
        //double Vcat = 2 * kcat_catalase * Etcat * y.H2O2_cyto * exp(-5.0e-2 *y.H2O2_cyto) ; 
        //ROS Transport 
        double V_IMAC = (IMAC_base + IMAC_max / (1 + IMAC_KSO2 / y.SO2_cyto)) * (IMAC_gbase + IMAC_gmax / (1 + exp(IMAC_kv * (IMAC_v0 + y.psi_mito)))) * y.psi_mito ;
        double vtrROS = -1.0e-1 * (-y.psi_mito - RT_F * log(y.SO2_mito / y.SO2_cyto)) / y.psi_mito * V_IMAC ; 
        //H2O2 Transport 
        double VdifH2O2 = c_difH2O2 * (y.H2O2_mito - y.H2O2_cyto) ; 

        //Outputs
        //Mito Ca
        f.J_uni = in.J_uni;      // from update_MCU
        f.V_mNCX = in.j_mNCX;     // from update_NCX_mito
        //Energetics
        f.VH_Ne = VH_Ne;   f.VH_SDH = VH_SDH;   f.VHu = VHu;
        f.Vh_leak = Vh_leak;   f.VANT = VANT;   f.V_ATPase = V_ATPase;
        f.V_IMAC = V_IMAC;   f.VNaH = VNaH;   f.VPiC = VPiC;   f.V_NO = V_NO, f.VNam = VNam;
        f.VKGa = VKGa; f.KG_Dph = KG_Dph ; f.KG_Dsub = KG_Dsub ; f.KG_Dnad = KG_Dnad ; 
        f.Va = Va ; f.Vb =Vb ; f.ID_Dnad = ID_Dnad ; f.ID_Dca = ID_Dca ;
        f.VCS = VCS;   f.VACO = VACO;   f.VIDH = VIDH;   f.VIDH_NADP = VIDH_NADP;
        f.VKGDH = VKGDH;   f.VSL = VSL;   f.VO2_SDH = VO2_SDH;
        f.VFH = VFH;   f.VMDH = VMDH;   f.VAAT = VAAT;
        //Redox
        f.VMnSOD = VMnSOD;     f.vtrROS = vtrROS; 
        f.VdifH2O2 = VdifH2O2;  f.VTHD = VTHD; 
        f.VGPXm = VGPXm;    f.VGRm = VGRm; 
        f.VPSSGm = VPSSGm; f.VGRXm = VGRXm; f.VGST = VGST; 
        f.VTxRm = VTxRm;    f.VTxPXm = VTxPXm; 
    }

    //Compute cyto fluxes
    void update_cyto_fluxes(const MitoSVs& y, MitoFluxes& f) const {
        //Superoxide to H2o2 cyto
        double VCuZnSOD = 2 * 1.2e3 * 2.5e-4 * (1.2e3 + 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1)) * EtCuZnSOD * y.SO2_cyto / (2.5e-4 * (2 * 1.2e3 + 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1)) + 1.2e3 * 2.4e1 * (1 + y.H2O2_cyto / 5.0e-1) * y.SO2_cyto) ; 
        //Glutathione System
        double VGPX = EtGPX * y.H2O2_cyto * y.GSH_cyto / (5.0e-3 * y.GSH_cyto +7.5e-1 * y.H2O2_cyto) ; 
        double VGR = kGR * EtGR / (1 + 6.0e-2 / y.GSSG_cyto + 1.5e-2 / NADPHc + 6.0e-2 / y.GSSG_cyto * 1.5e-2 / NADPHc) ; //VGSS replaced with y.GSSG_cyto
        //Glutaredoxin System (Grx)
        double VGRX = kgrx * KeqGRX * pow(y.GSH_cyto,2) * GrxT * y.PSSG_cyto / ( (y.GSSG_cyto + KeqGRX * pow(y.GSH_cyto,2)) * (KeqGRX * pow(y.GSH_cyto,2) * GrxT / (y.GSSG_cyto + KeqGRX * pow(y.GSH_cyto,2)) + KmGrx) * (y.PSSG_cyto + KmPSSG) ); //VGSS replaced with y.GSSG_cyto
        double VPSSGi = kcatPSH * EtPSH * (PSSGT - y.PSSG_cyto) / (1 + (kmGSH / y.GSH_cyto) / (1 + y.H2O2_cyto / kactH2O2)) ; 
        //Thioredoxin System 
        double TrxSS = TrxT - y.TRXSH2_cyto ; 
        double VTxPX = EoTxPX * y.H2O2_cyto * y.TRXSH2_cyto / (Phi2Trx *y.TRXSH2_cyto + Phi1Trx *y.H2O2_cyto) ; 
        double VTxR = Etxr * kcXR / (1 + KMTrxSS / TrxSS + KMnadph / NADPHc + KMTrxSS/TrxSS * KMnadph / NADPHc) ; 
        //Extra-matrix catalase
        double Vcat = 2 * kcat_catalase * Etcat * y.H2O2_cyto * exp(-5.0e-2 *y.H2O2_cyto) ; 
        //Outputs
        f.VCuZnSOD = VCuZnSOD ; f.VGPX = VGPX ; f.VGR = VGR ; f.VPSSGi = VPSSGi ; 
        f.VTxPX = VTxPX ; f.VTxR = VTxR ; f.Vcat = Vcat; f.VGRX = VGRX ; 
    }
};
