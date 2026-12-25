/*
 * cuGMEC
 *
 * Copyright (C) 2025 Shiyang Liu
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#pragma once

#include <mpi.h>
#include <nccl.h>
#include <cuda_runtime.h>
#include <device_launch_parameters.h>
#include <cub/cub.cuh>
#include <cudss.h>
#include <cufft.h>
#include <cusparse_v2.h>
#include <omp.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "cuGMEC_setup.h"

using mhdComplex = std::conditional_t<std::is_same_v<mhdReal, double>, cufftDoubleComplex, cufftComplex>;

template <int ratioDt, picType particle, typename orbitReal>
__global__ void PICDiagOrbit(orbitReal* __restrict__ pic1d, orbitReal* __restrict__ pic2d,
                             orbitReal* __restrict__ phaseSpaceMapping);

__global__ void PICInitSortIds(int* __restrict__ sort_ids);

__global__ void PICReorderValues(int* __restrict__ sort_ids, picReal* __restrict__ values_in,
                                 picReal* __restrict__ values_out);

#define RESET "\033[0m"
#define RED "\033[31m"
#define BLUE "\033[34m"
#define CYAN "\033[36m"
#define BLACK "\033[30m"
#define WHITE "\033[37m"
#define GREEN "\033[32m"
#define YELLOW "\033[33m"
#define MAGENTA "\033[35m"
#define BOLDRED "\033[1m\033[31m"
#define BOLDBLUE "\033[1m\033[34m"
#define BOLDCYAN "\033[1m\033[36m"
#define BOLDBLACK "\033[1m\033[30m"
#define BOLDWHITE "\033[1m\033[37m"
#define BOLDGREEN "\033[1m\033[32m"
#define BOLDYELLOW "\033[1m\033[33m"
#define BOLDMAGENTA "\033[1m\033[35m"

// clang-format off

#define CHECK_CALL(cmd, ok, label, fmt, arg)                                                                           \
    do {                                                                                                               \
        auto err = (cmd);                                                                                              \
        if (err != (ok)) {                                                                                             \
            printf("Failed: " label " error %s:%d '" fmt "'\n", __FILE__, __LINE__, (arg));                            \
            exit(EXIT_FAILURE);                                                                                        \
        }                                                                                                              \
    } while (0)

#define MPICHECK(cmd)      CHECK_CALL(cmd, MPI_SUCCESS,             "MPI",      "%d", err)
#define NCCLCHECK(cmd)     CHECK_CALL(cmd, ncclSuccess,             "NCCL",     "%s", ncclGetErrorString(err))
#define CUDACHECK(cmd)     CHECK_CALL(cmd, cudaSuccess,             "CUDA",     "%s", cudaGetErrorString(err))
#define CUDSSCHECK(cmd)    CHECK_CALL(cmd, CUDSS_STATUS_SUCCESS,    "CUDSS",    "%d", err)
#define CUSPARSECHECK(cmd) CHECK_CALL(cmd, CUSPARSE_STATUS_SUCCESS, "CUSPARSE", "%d", err)
#define CUFFTCHECK(cmd)    CHECK_CALL(cmd, CUFFT_SUCCESS,           "CUFFT",    "%d", err)
struct HybridModelConfig {
    struct HyperDiffPair  { bool enable; double coef; };

    struct Scale          { int devNums, hostNums, hostId, localId, gridNx, gridNy, gridNz, NFP, gridGhost, ppcNums, tubes; } scale;
    struct Normalization  { double B0, L0, VA0, RHO0, RHO1, PSITMAX, dt; } norm;
    struct HyperDiffusion { HyperDiffPair A, Phi, dNe, dTe, dP; } hyperDiff;
    struct SpeciesConfig  { bool enable; double mass, charge, beta, vmin, vmax, vb, deltaV, lambda0, deltaLambda2; } ion, alpha, beam;
    struct Time           { int total, diag, output; } time;
    struct Filter         { int leftN, rightN; } filter;
    struct NFFTSize       { int time, batch, freq; };  NFFTSize nFFT;
    struct MFFTSize       { int time; };               MFFTSize mFFT;
    struct DiagFlags      { bool amplitude, frequency, Eparallel, density, diffusivity, ZFDrive, shearing, checkNAN; } diag;
    struct OutputFlags    { bool Phi, A, dNe, dTe, dP, dPi, dPa, dPb; } output;
};
// clang-format on

template <typename mhdReal, typename picReal>
class HybridModel {

  public:
    HybridModel(const HybridModelConfig& cfg)
        :

          devNums{cfg.scale.devNums}, hostNums{cfg.scale.hostNums}, hostId{cfg.scale.hostId},
          localId{cfg.scale.localId}, gridNx{cfg.scale.gridNx}, gridNy{cfg.scale.gridNy}, gridNz{cfg.scale.gridNz},
          equilNz{cfg.scale.NFP == 1 ? 1 : cfg.scale.gridNz}, NFP{cfg.scale.NFP}, gridGhost{cfg.scale.gridGhost},
          ppcNums{cfg.scale.ppcNums}, tubes{cfg.scale.tubes},

          hostNy{gridNy / hostNums}, devNy{hostNy / devNums}, gridNxz{gridNx * gridNz}, gridNxPlusGhost{gridNx},
          gridNyPlusGhost{gridNy + 2 * gridGhost}, gridNzPlusGhost{gridNz + 2 * gridGhost}, cellNx{gridNxPlusGhost - 1},
          cellNy{gridNyPlusGhost - 1}, cellNz{gridNzPlusGhost - 1}, cellNxz{cellNx * cellNz},
          picHost{gridNx * gridNy * gridNz / hostNums * ppcNums}, picDev{picHost / devNums}, gridDx{1.0 / (gridNx - 1)},
          gridDy{2.0 * PI / gridNy}, gridDz{2.0 * PI / tubes / gridNz}, x0{0.0}, x1{1.0}, x0PlusGhost{x0},
          x1PlusGhost{x1}, y0{-PI}, y1{PI}, y0PlusGhost{y0 - (gridGhost - 0.5) * gridDy},
          y1PlusGhost{y1 + (gridGhost - 0.5) * gridDy}, z0{-PI / tubes}, z1{PI / tubes},
          z0PlusGhost{z0 - (gridGhost - 0.5) * gridDz}, z1PlusGhost{z1 + (gridGhost - 0.5) * gridDz},

          B0{cfg.norm.B0}, L0{cfg.norm.L0}, VA0{cfg.norm.VA0}, RHO0{cfg.norm.RHO0}, RHO1{cfg.norm.RHO1},
          PSITMAX{cfg.norm.PSITMAX}, NormQE{QE / (B0 * L0 * L0 / MU0 / VA0)}, dt{cfg.norm.dt},

          nablaPerp2A{cfg.hyperDiff.A}, nablaPerp2Phi{cfg.hyperDiff.Phi}, nablaPerp2dNe{cfg.hyperDiff.dNe},
          nablaPerp2dTe{cfg.hyperDiff.dTe}, nablaPerp2dP{cfg.hyperDiff.dP},

          ifIon{cfg.ion.enable}, IonMass{cfg.ion.mass}, IonChar{cfg.ion.charge}, IonBeta{cfg.ion.beta},
          IonVmin{cfg.ion.vmin}, IonVmax{cfg.ion.vmax}, IonVb{cfg.ion.vb}, IonDeltaV{cfg.ion.deltaV},
          IonLambda0{cfg.ion.lambda0}, IonDeltaLambda2{cfg.ion.deltaLambda2},

          ifAlpha{cfg.alpha.enable}, AlphaMass{cfg.alpha.mass}, AlphaChar{cfg.alpha.charge}, AlphaBeta{cfg.alpha.beta},
          AlphaVmin{cfg.alpha.vmin}, AlphaVmax{cfg.alpha.vmax}, AlphaVb{cfg.alpha.vb}, AlphaDeltaV{cfg.alpha.deltaV},
          AlphaLambda0{cfg.alpha.lambda0}, AlphaDeltaLambda2{cfg.alpha.deltaLambda2},

          ifBeam{cfg.beam.enable}, BeamMass{cfg.beam.mass}, BeamChar{cfg.beam.charge}, BeamBeta{cfg.beam.beta},
          BeamVmin{cfg.beam.vmin}, BeamVmax{cfg.beam.vmax}, BeamVb{cfg.beam.vb}, BeamDeltaV{cfg.beam.deltaV},
          BeamLambda0{cfg.beam.lambda0}, BeamDeltaLambda2{cfg.beam.deltaLambda2},

          totalSteps{cfg.time.total}, diagSteps{cfg.time.diag}, outputSteps{cfg.time.output}, leftN{cfg.filter.leftN},
          rightN{cfg.filter.rightN}, nFFTTimeSize{cfg.nFFT.time}, nFFTBatchSize{cfg.nFFT.batch},
          nFFTFreqSize{cfg.nFFT.freq}, mFFTTimeSize{cfg.mFFT.time},

          ifDiagAmplitude{cfg.diag.amplitude}, ifDiagFrequency{cfg.diag.frequency}, ifDiagEparallel{cfg.diag.Eparallel},
          ifDiagDensity{cfg.diag.density}, ifDiagDiffusivity{cfg.diag.diffusivity}, ifDiagZFDrive{cfg.diag.ZFDrive},
          ifDiagShearing{cfg.diag.shearing}, ifCheckNAN{cfg.diag.checkNAN},

          ifOutputPhi{cfg.output.Phi}, ifOutputA{cfg.output.A}, ifOutputdNe{cfg.output.dNe},
          ifOutputdTe{cfg.output.dTe}, ifOutputdP{cfg.output.dP}, ifOutputdPi{cfg.output.dPi},
          ifOutputdPa{cfg.output.dPa}, ifOutputdPb{cfg.output.dPb} {

        if (hostId == 0) {

            {
                std::cout << BOLDRED << std::endl;
                std::cout << "  ______   _     _    ______   __    __   ________  ______" << std::endl;
                std::cout << " / _____| | |   | |  / _____| |  \\  /  | |  _____/ / _____|" << std::endl;
                std::cout << "| |       | |   | | | |       |   \\/   | | |      | |" << std::endl;
                std::cout << "| |       | |   | | | |       |        | | |___   | |" << std::endl;
                std::cout << "| |       | |   | | | |    _  | |\\  /| | |  ___|  | |" << std::endl;
                std::cout << "| |       | |   | | | |   | | | | \\/ | | | |      | |" << std::endl;
                std::cout << "| |_____  | |___| | | |___| | | |    | | | |_____ | |_____" << std::endl;
                std::cout << " \\______|  \\_____/   \\______| |_|    |_| |_______\\ \\______|" << std::endl;
                std::cout << RESET << std::endl;
            }

            std::cout << std::endl;
            std::cout << BOLDYELLOW << "Start: Initialize Gyrokinetic-MHD Hybrid Model." << std::endl;
            std::cout << "gridNx: " << gridNx << ", gridNy: " << gridNy << ", gridNz: " << gridNz << "." << std::endl;
            std::cout << "hostNums: " << hostNums << ", devNums: " << devNums << "." << std::endl;
            std::cout << "picHost: " << picHost << ", picDev: " << picDev << "." << std::endl;
            logDone();
        }
    }

    ~HybridModel() {}
    // clang-format off
	/*------------------------------------------------------Model Parameters------------------------------------------------------*/

	const double QE = 1.6021766208e-19;
	const double MP = 1.672621637e-27;
	const double PI = 3.1415926535897932;
	const double MU0 = 4.0 * PI * 1.0e-7;
	const double KEV = 1000.0 * QE;

	const int devNums;
	const int hostNums, hostId, localId;
	const int gridNx, gridNy, gridNz, equilNz, NFP;
	const int gridGhost, ppcNums, tubes;

	const int hostNy, devNy, gridNxz;
	const int gridNxPlusGhost, gridNyPlusGhost, gridNzPlusGhost;
	const int cellNx, cellNy, cellNz, cellNxz;
	const int picHost, picDev;
	const double gridDx, gridDy, gridDz;
	const double x0, x1, x0PlusGhost, x1PlusGhost;
	const double y0, y1, y0PlusGhost, y1PlusGhost;
	const double z0, z1, z0PlusGhost, z1PlusGhost;

	const double B0, L0, VA0, RHO0, RHO1, PSITMAX, NormQE, dt;

	const HybridModelConfig::HyperDiffPair nablaPerp2A;
	const HybridModelConfig::HyperDiffPair nablaPerp2Phi;
	const HybridModelConfig::HyperDiffPair nablaPerp2dNe;
	const HybridModelConfig::HyperDiffPair nablaPerp2dTe;
	const HybridModelConfig::HyperDiffPair nablaPerp2dP;

	const bool ifIon;
	const double IonMass;
	const double IonChar;
	const double IonBeta;
	const double IonVmin;
	const double IonVmax;
	const double IonVb;
	const double IonDeltaV;
	const double IonLambda0;
	const double IonDeltaLambda2;

	const bool ifAlpha;
	const double AlphaMass;
	const double AlphaChar;
	const double AlphaBeta;
	const double AlphaVmin;
	const double AlphaVmax;
	const double AlphaVb;
	const double AlphaDeltaV;
	const double AlphaLambda0;
	const double AlphaDeltaLambda2;

	const bool ifBeam;
	const double BeamMass;
	const double BeamChar;
	const double BeamBeta;
	const double BeamVmin;
	const double BeamVmax;
	const double BeamVb;
	const double BeamDeltaV;
	const double BeamLambda0;
	const double BeamDeltaLambda2;

	/*---------------------------------------------------MHD Equilibrium on CPU---------------------------------------------------*/

	double*** q; double*** q_px;
	double*** psip; double*** psip_px;

	double*** Ni; double*** Ni_px;
	double*** Ti; double*** Ti_px;
	double*** Pi; double*** Pi_px;
	double*** Ne; double*** Ne_px;
	double*** Te; double*** Te_px;
	double*** Pe; double*** Pe_px;
	double*** Na; double*** Na_px;
	double*** Ta; double*** Ta_px;
	double*** Nb; double*** Nb_px;
	double*** Tb; double*** Tb_px;

	double*** B; double*** B_px; double*** B_py; double*** B_pz;
	double*** B_px2; double*** B_pxy; double*** B_pxz;
	double*** B_py2; double*** B_pyz; double*** B_pz2;

	double*** J; double*** J_px; double*** J_py; double*** J_pz;
	double*** Bny; double*** Bny_px; double*** Bny_py; double*** Bny_pz;
	double*** Va; double*** Va_px; double*** Va_py; double*** Va_pz;
	double*** Rho; double*** Rho_px; double*** Rho_py; double*** Rho_pz;
	double*** JpB; double*** JpB_px; double*** JpB_py; double*** JpB_pz;
	double*** R; double*** R_px; double*** R_py; double*** R_pz;
	double*** Z; double*** Z_px; double*** Z_py; double*** Z_pz;

	double*** gconxx; double*** gconxx_px; double*** gconxx_py; double*** gconxx_pz;
	double*** gconxy; double*** gconxy_px; double*** gconxy_py; double*** gconxy_pz;
	double*** gconyy; double*** gconyy_px; double*** gconyy_py; double*** gconyy_pz;
	double*** gconxz; double*** gconxz_px; double*** gconxz_py; double*** gconxz_pz;
	double*** gconyz; double*** gconyz_px; double*** gconyz_py; double*** gconyz_pz;
	double*** gconzz; double*** gconzz_px; double*** gconzz_py; double*** gconzz_pz;
	double*** gcovxx; double*** gcovxx_px; double*** gcovxx_py; double*** gcovxx_pz;
	double*** gcovxy; double*** gcovxy_px; double*** gcovxy_py; double*** gcovxy_pz;
	double*** gcovyy; double*** gcovyy_px; double*** gcovyy_py; double*** gcovyy_pz;
	double*** gcovxz; double*** gcovxz_px; double*** gcovxz_py; double*** gcovxz_pz;
	double*** gcovyz; double*** gcovyz_px; double*** gcovyz_py; double*** gcovyz_pz;
	double*** gcovzz; double*** gcovzz_px; double*** gcovzz_py; double*** gcovzz_pz;

	double*** SFAconxx; double*** SFAconxx_px; double*** SFAconxx_py; double*** SFAconxx_pz;
	double*** SFAconxy; double*** SFAconxy_px; double*** SFAconxy_py; double*** SFAconxy_pz;
	double*** SFAconyy; double*** SFAconyy_px; double*** SFAconyy_py; double*** SFAconyy_pz;
	double*** SFAconxz; double*** SFAconxz_px; double*** SFAconxz_py; double*** SFAconxz_pz;
	double*** SFAconyz; double*** SFAconyz_px; double*** SFAconyz_py; double*** SFAconyz_pz;
	double*** SFAconzz; double*** SFAconzz_px; double*** SFAconzz_py; double*** SFAconzz_pz;
	double*** SFAcovxx; double*** SFAcovxx_px; double*** SFAcovxx_py; double*** SFAcovxx_pz;
	double*** SFAcovxy; double*** SFAcovxy_px; double*** SFAcovxy_py; double*** SFAcovxy_pz;
	double*** SFAcovyy; double*** SFAcovyy_px; double*** SFAcovyy_py; double*** SFAcovyy_pz;
	double*** SFAcovxz; double*** SFAcovxz_px; double*** SFAcovxz_py; double*** SFAcovxz_pz;
	double*** SFAcovyz; double*** SFAcovyz_px; double*** SFAcovyz_py; double*** SFAcovyz_pz;
	double*** SFAcovzz; double*** SFAcovzz_px; double*** SFAcovzz_py; double*** SFAcovzz_pz;

	/*--------------------------------------------------MHD Perturbation on CPU---------------------------------------------------*/

	mhdReal** h_qtheta;

	mhdReal*** h_w;
	mhdReal*** h_A;
	mhdReal*** h_dNe;
	mhdReal*** h_dTe;
	mhdReal*** h_dP;
	mhdReal*** h_Phi;
	mhdReal*** h_dJpB;
	mhdReal*** h_dPe;

	/*-----------------------------------------------Coefficient Compression on CPU-----------------------------------------------*/

	/*-------------------------------------------Linear-------------------------------------------*/

	mhdReal*** h_A_w; mhdReal*** h_A_px_w; mhdReal*** h_A_py_w; mhdReal*** h_A_pz_w;
	mhdReal*** h_dJpB_w; mhdReal*** h_dJpB_px_w; mhdReal*** h_dJpB_py_w; mhdReal*** h_dJpB_pz_w;
	mhdReal*** h_dP_w; mhdReal*** h_dP_px_w; mhdReal*** h_dP_py_w; mhdReal*** h_dP_pz_w;
	mhdReal*** h_w_py_w; mhdReal*** h_w_pz_w; mhdReal*** h_w_Phi;

	double*** h_Phi_w;
	double*** h_Phi_px_w; double*** h_Phi_pz_w;
	double*** h_Phi_px2_w;  double*** h_Phi_pxz_w; double*** h_Phi_pz2_w;

	double*** h_A_resistive;
	double*** h_A_px_resistive; double*** h_A_pz_resistive;
	double*** h_A_px2_resistive; double*** h_A_pxz_resistive; double*** h_A_pz2_resistive;

	double*** h_F_perp2;
	double*** h_F_px_perp2; double*** h_F_pz_perp2;
	double*** h_F_px2_perp2; double*** h_F_pxz_perp2; double*** h_F_pz2_perp2;

	mhdReal*** h_A_dJpB;
	mhdReal*** h_A_px_dJpB;  mhdReal*** h_A_pz_dJpB;
	mhdReal*** h_A_px2_dJpB;  mhdReal*** h_A_pxz_dJpB; mhdReal*** h_A_pz2_dJpB;

	mhdReal*** h_Phi_A; mhdReal*** h_Phi_px_A; mhdReal*** h_Phi_py_A; mhdReal*** h_Phi_pz_A;
	mhdReal*** h_dNe_A; mhdReal*** h_dNe_px_A; mhdReal*** h_dNe_py_A; mhdReal*** h_dNe_pz_A;
	mhdReal*** h_A_A; mhdReal*** h_A_px_A; mhdReal*** h_A_py_A; mhdReal*** h_A_pz_A;

	mhdReal*** h_Phi_dNe; mhdReal*** h_Phi_px_dNe; mhdReal*** h_Phi_py_dNe; mhdReal*** h_Phi_pz_dNe;
	mhdReal*** h_dPe_dNe; mhdReal*** h_dPe_px_dNe; mhdReal*** h_dPe_py_dNe; mhdReal*** h_dPe_pz_dNe;
	mhdReal*** h_dJpB_dNe; mhdReal*** h_dJpB_px_dNe; mhdReal*** h_dJpB_py_dNe; mhdReal*** h_dJpB_pz_dNe;
	mhdReal*** h_A_dNe; mhdReal*** h_A_px_dNe; mhdReal*** h_A_py_dNe; mhdReal*** h_A_pz_dNe;

	mhdReal*** h_Phi_dTe; mhdReal*** h_Phi_px_dTe; mhdReal*** h_Phi_py_dTe; mhdReal*** h_Phi_pz_dTe;
	mhdReal*** h_dTe_dTe; mhdReal*** h_dTe_px_dTe; mhdReal*** h_dTe_py_dTe; mhdReal*** h_dTe_pz_dTe;
	mhdReal*** h_dNe_dTe; mhdReal*** h_dNe_px_dTe; mhdReal*** h_dNe_py_dTe; mhdReal*** h_dNe_pz_dTe;

	mhdReal*** h_Phi_dP; mhdReal*** h_Phi_px_dP; mhdReal*** h_Phi_py_dP; mhdReal*** h_Phi_pz_dP;

	mhdReal*** h_Ne0; mhdReal*** h_Te0;
	mhdReal*** h_Ne0_px; mhdReal*** h_Te0_px;

	mhdReal*** h_F2perp2;
	mhdReal*** h_A2dJpB;
	mhdReal*** h_Phi2w;
	mhdReal*** h_wdPAdJpB2w;
	mhdReal*** h_APhidNe2A;
	mhdReal*** h_dPePhiAdJpB2dNe;
	mhdReal*** h_PhidTedNe2dTe;
	mhdReal*** h_Phi2dP;

	/*-----------------------------------------Nonlinear------------------------------------------*/

	mhdReal*** h_wPhi_w; mhdReal*** h_AdJpB_w;
	mhdReal*** h_PhiA_A; mhdReal*** h_NeA_A;
	mhdReal*** h_AdJpB_dNe; mhdReal*** h_dNePhi_dNe;
	mhdReal*** h_PhiTe_dTe; mhdReal*** h_PhiTeA_dTe;
	mhdReal*** h_dPPhi_dP;

	/*-------------------------------------------------------Matrix on CPU--------------------------------------------------------*/

	std::vector<int> matrix_i;
	std::vector<int> matrix_j;
	std::vector<mhdReal> matrix_v;

	/*--------------------------------------------------MHD Perturbation on GPU---------------------------------------------------*/

	mhdReal** d_qtheta;

	mhdReal** d_w;
	mhdReal** d_A;
	mhdReal** d_dNe;
	mhdReal** d_dTe;
	mhdReal** d_dP;
	mhdReal** d_Phi;
	mhdReal** d_dJpB;
	mhdReal** d_dPe;

	mhdReal** d_w_beg; mhdReal** d_w_midl; mhdReal** d_w_midr; mhdReal** d_w_end;
	mhdReal** d_A_beg; mhdReal** d_A_midl; mhdReal** d_A_midr; mhdReal** d_A_end;
	mhdReal** d_dNe_beg; mhdReal** d_dNe_midl; mhdReal** d_dNe_midr; mhdReal** d_dNe_end;
	mhdReal** d_dTe_beg; mhdReal** d_dTe_midl; mhdReal** d_dTe_midr; mhdReal** d_dTe_end;
	mhdReal** d_dP_beg; mhdReal** d_dP_midl; mhdReal** d_dP_midr; mhdReal** d_dP_end;
	mhdReal** d_Phi_midl; mhdReal** d_Phi_midr;
	mhdReal** d_dJpB_midl; mhdReal** d_dJpB_midr;
	mhdReal** d_dPe_midl; mhdReal** d_dPe_midr;
	mhdReal** d_dPi_midl; mhdReal** d_dPi_midr;
	mhdReal** d_dPa_midl; mhdReal** d_dPa_midr;
	mhdReal** d_dPb_midl; mhdReal** d_dPb_midr;
	mhdReal** d_dNi_midl; mhdReal** d_dNi_midr;
	mhdReal** d_dNa_midl; mhdReal** d_dNa_midr;
	mhdReal** d_dNb_midl; mhdReal** d_dNb_midr;
	mhdReal** d_Apt_midl; mhdReal** d_Apt_midr;

	/*-----------------------------------------------Coefficient Compression on GPU-----------------------------------------------*/

	/*-------------------------------------------Linear-------------------------------------------*/

	mhdReal** d_Ne0; mhdReal** d_Te0;
	mhdReal** d_Ne0_px; mhdReal** d_Te0_px;

    mhdReal** d_w2Phi;
    mhdReal** d_Phi2w;
	mhdReal** d_A2dJpB;
	mhdReal** d_wdPAdJpB2w;
	mhdReal** d_APhidNe2A;
	mhdReal** d_dPePhiAdJpB2dNe;
	mhdReal** d_PhidTedNe2dTe;
	mhdReal** d_Phi2dP;

	/*-----------------------------------------Nonlinear------------------------------------------*/

	mhdReal** d_wPhi_w; mhdReal** d_AdJpB_w;
	mhdReal** d_PhiA_A; mhdReal** d_NeA_A;
	mhdReal** d_AdJpB_dNe; mhdReal** d_dNePhi_dNe;
	mhdReal** d_PhiTe_dTe; mhdReal** d_PhiTeA_dTe;
	mhdReal** d_dPPhi_dP;

	/*-------------------------------------------------------Matrix on GPU--------------------------------------------------------*/

	int** d_laplacianCsrR;
	int** d_laplacianCsrC;
	mhdReal** d_laplacianCsrV;

	int** d_resistiveCsrR;
	int** d_resistiveCsrC;
	mhdReal** d_resistiveCsrV;

	int** d_PhiCsrR;
	int** d_PhiCsrC;
	mhdReal** d_PhiCsrV;

	int** d_dNeCsrR;
	int** d_dNeCsrC;
	mhdReal** d_dNeCsrV;

	int** d_dTeCsrR;
	int** d_dTeCsrC;
	mhdReal** d_dTeCsrV;

	int** d_dPCsrR;
	int** d_dPCsrC;
	mhdReal** d_dPCsrV;

	std::vector<std::vector<cudaStream_t>> cudaStreams;
	std::vector<std::vector<cudssHandle_t>> cudssHandles;

	std::vector<std::vector<cudssConfig_t>> laplacianConfigs;
	std::vector<std::vector<cudssData_t>> laplacianDatas;
	std::vector<std::vector<cudssMatrix_t>> laplacianAs;
	std::vector<std::vector<cudssMatrix_t>> laplacianXs;
	std::vector<std::vector<cudssMatrix_t>> laplacianBs;

	std::vector<std::vector<cudssConfig_t>> resistiveConfigs;
	std::vector<std::vector<cudssData_t>> resistiveDatas;
	std::vector<std::vector<cudssMatrix_t>> resistiveAs;
	std::vector<std::vector<cudssMatrix_t>> resistiveXs;
	std::vector<std::vector<cudssMatrix_t>> resistiveBs;

	std::vector<std::vector<cudssConfig_t>> PhiConfigs;
	std::vector<std::vector<cudssData_t>> PhiDatas;
	std::vector<std::vector<cudssMatrix_t>> PhiAs;
	std::vector<std::vector<cudssMatrix_t>> PhiXs;
	std::vector<std::vector<cudssMatrix_t>> PhiBs;

	std::vector<std::vector<cudssConfig_t>> dNeConfigs;
	std::vector<std::vector<cudssData_t>> dNeDatas;
	std::vector<std::vector<cudssMatrix_t>> dNeAs;
	std::vector<std::vector<cudssMatrix_t>> dNeXs;
	std::vector<std::vector<cudssMatrix_t>> dNeBs;

	std::vector<std::vector<cudssConfig_t>> dTeConfigs;
	std::vector<std::vector<cudssData_t>> dTeDatas;
	std::vector<std::vector<cudssMatrix_t>> dTeAs;
	std::vector<std::vector<cudssMatrix_t>> dTeXs;
	std::vector<std::vector<cudssMatrix_t>> dTeBs;

	std::vector<std::vector<cudssConfig_t>> dPConfigs;
	std::vector<std::vector<cudssData_t>> dPDatas;
	std::vector<std::vector<cudssMatrix_t>> dPAs;
	std::vector<std::vector<cudssMatrix_t>> dPXs;
	std::vector<std::vector<cudssMatrix_t>> dPBs;

	/*------------------------------------------------------Particle in Cell------------------------------------------------------*/

	picReal IonConst;
	picReal AlphaConst;
	picReal BeamConst;
	picReal IonEPphiLambda[6];
	picReal AlphaEPphiLambda[6];
	picReal BeamEPphiLambda[6];

	mhdReal*** h_globalPi;
	mhdReal*** h_globalPa;
	mhdReal*** h_globalPb;
	mhdReal*** h_globalNi;
	mhdReal*** h_globalNa;
	mhdReal*** h_globalNb;

	mhdReal** d_globalA; mhdReal** d_globalPhi; mhdReal** d_globalApt;
	mhdReal** d_globalPi; mhdReal** d_globalPa; mhdReal** d_globalPb;
	mhdReal** d_globalNi; mhdReal** d_globalNa; mhdReal** d_globalNb;

	picReal** h_pic1d; picReal** h_pic2d; picReal** h_pic3d;
	picReal** d_pic1d; picReal** d_pic2d; picReal** d_pic3d;

	int** h_Ion_keys;
	picReal** h_Ion_values;

	int** h_Alpha_keys;
	picReal** h_Alpha_values;

	int** h_Beam_keys;
	picReal** h_Beam_values;

	int** d_Ion_keys_in;
	int** d_Ion_keys_out;
	int** d_Ion_sort_ids_in;
	int** d_Ion_sort_ids_out;
	picReal** d_Ion_values_in;
	picReal** d_Ion_values_out;

	int** d_Alpha_keys_in;
	int** d_Alpha_keys_out;
	int** d_Alpha_sort_ids_in;
	int** d_Alpha_sort_ids_out;
	picReal** d_Alpha_values_in;
	picReal** d_Alpha_values_out;

	int** d_Beam_keys_in;
	int** d_Beam_keys_out;
	int** d_Beam_sort_ids_in;
	int** d_Beam_sort_ids_out;
	picReal** d_Beam_values_in;
	picReal** d_Beam_values_out;

	picReal** h_IonPhaseSpaceMapping;
	picReal** h_AlphaPhaseSpaceMapping;
	picReal** h_BeamPhaseSpaceMapping;

	picReal** d_IonPhaseSpaceMapping;
	picReal** d_AlphaPhaseSpaceMapping;
	picReal** d_BeamPhaseSpaceMapping;

	/*-------------------------------------------------------Runtime Config-------------------------------------------------------*/

	const int totalSteps, diagSteps, outputSteps;
	const int leftN, rightN;
	const int nFFTTimeSize, nFFTBatchSize, nFFTFreqSize;
	const int mFFTTimeSize;

	const bool ifDiagAmplitude, ifDiagFrequency, ifDiagEparallel, ifDiagDensity, ifDiagDiffusivity, ifDiagZFDrive,
	    ifDiagShearing, ifCheckNAN;
	const bool ifOutputPhi, ifOutputA, ifOutputdNe, ifOutputdTe, ifOutputdP, ifOutputdPi, ifOutputdPa, ifOutputdPb;

	/*---------------------------------------------------Diagnostic on CPU/GPU----------------------------------------------------*/

	std::vector<mhdReal> h_amplitude; std::vector<mhdReal> h_frequency; std::vector<mhdReal> h_shearing;
	std::vector<mhdReal> h_modeReal; std::vector<mhdReal> h_modeImag;
	std::vector<mhdReal> h_Epara;    std::vector<mhdReal> h_EparaES;
	std::vector<mhdReal> h_MaxwellDrive; std::vector<mhdReal> h_ReynoldsDrive; std::vector<mhdReal> h_dwdtTotal;
	std::vector<mhdReal> h_IonDensity;   std::vector<mhdReal> h_AlphaDensity;   std::vector<mhdReal> h_BeamDensity;
	std::vector<mhdReal> h_IonDiffusivity; std::vector<mhdReal> h_AlphaDiffusivity; std::vector<mhdReal> h_BeamDiffusivity;

	mhdReal** d_amplitude; mhdReal** d_frequency; mhdReal** d_shearing;
	mhdReal** d_modeReal;  mhdReal** d_modeImag;
	mhdReal** d_Epara;     mhdReal** d_EparaES;
	mhdReal** d_MaxwellDrive; mhdReal** d_ReynoldsDrive; mhdReal** d_dwdtTotal;
	mhdReal** d_Maxwell;      mhdReal** d_Reynolds;
	mhdReal** d_IonDensity;   mhdReal** d_AlphaDensity;   mhdReal** d_BeamDensity;
	mhdReal** d_IonDiffusivity; mhdReal** d_AlphaDiffusivity; mhdReal** d_BeamDiffusivity;

	int** d_NANFlag;

	/*--------------------------------------------------Output Totals on CPU/GPU--------------------------------------------------*/

	std::vector<mhdReal> h_totalPhi; std::vector<mhdReal> h_totalA;
	std::vector<mhdReal> h_totaldNe; std::vector<mhdReal> h_totaldTe; std::vector<mhdReal> h_totaldP;
	std::vector<mhdReal> h_totaldPi; std::vector<mhdReal> h_totaldPa; std::vector<mhdReal> h_totaldPb;
    std::vector<mhdReal> h_IonPhaseDeltaF; std::vector<mhdReal> h_AlphaPhaseDeltaF; std::vector<mhdReal> h_BeamPhaseDeltaF;
    std::vector<mhdReal> h_IonPitchDeltaF; std::vector<mhdReal> h_AlphaPitchDeltaF; std::vector<mhdReal> h_BeamPitchDeltaF;
    std::vector<mhdReal> h_IonPhasePower; std::vector<mhdReal> h_AlphaPhasePower; std::vector<mhdReal> h_BeamPhasePower;
    std::vector<mhdReal> h_IonPitchPower; std::vector<mhdReal> h_AlphaPitchPower; std::vector<mhdReal> h_BeamPitchPower;

	mhdReal** d_totalPhi; mhdReal** d_totalA;
	mhdReal** d_totaldNe; mhdReal** d_totaldTe; mhdReal** d_totaldP;
	mhdReal** d_totaldPi; mhdReal** d_totaldPa; mhdReal** d_totaldPb;
    mhdReal** d_IonPhaseDeltaF; mhdReal** d_AlphaPhaseDeltaF; mhdReal** d_BeamPhaseDeltaF;
    mhdReal** d_IonPitchDeltaF; mhdReal** d_AlphaPitchDeltaF; mhdReal** d_BeamPitchDeltaF;
    mhdReal** d_IonPhasePower; mhdReal** d_AlphaPhasePower; mhdReal** d_BeamPhasePower;
    mhdReal** d_IonPitchPower; mhdReal** d_AlphaPitchPower; mhdReal** d_BeamPitchPower;

	/*------------------------------------------------Select Mode NM Buffer on GPU------------------------------------------------*/

	mhdComplex** d_nmLocal;   mhdComplex** d_nmGlobal;   mhdComplex** d_nmRefined;

	/*----------------------------------------------cuFFT Plan and Frequency Buffer-----------------------------------------------*/

	std::vector<cufftHandle> d_nPlanR2Cs; std::vector<cufftHandle> d_nPlanC2Rs;
	std::vector<cufftHandle> d_mPlanC2Cs;
	cufftDoubleComplex** d_nFreqd; cufftComplex** d_nFreqf;

	/*---------------------------------------------------CUB Radix Sort Storage---------------------------------------------------*/

	void** d_Ion_storage;   std::vector<size_t> d_Ion_storage_bytes;
	void** d_Alpha_storage; std::vector<size_t> d_Alpha_storage_bytes;
	void** d_Beam_storage;  std::vector<size_t> d_Beam_storage_bytes;

	/*--------------------------------------------------------CUDA Events---------------------------------------------------------*/

	std::vector<cudaEvent_t> startEvents; std::vector<cudaEvent_t> endEvents;
	std::vector<float> elapsedTime;
    // clang-format on
    /*----------------------------------------------------------Function----------------------------------------------------------*/

    void logStart(const char* msg) const {
        if (hostId == 0)
            std::cout << BOLDYELLOW << "Start: " << msg << std::endl;
    }
    void logDone() const {
        if (hostId == 0)
            std::cout << BOLDGREEN << "Done." << RESET << std::endl << std::endl;
    }
    class Rand01 {

      public:
        Rand01() : mt_gen{std::random_device()()}, rnd_dist{0.0, 1.0} {}
        ~Rand01() {}
        double operator()() { return rnd_dist(mt_gen); }

        std::mt19937_64 mt_gen;
        std::uniform_real_distribution<double> rnd_dist;
    };
    class RandNormal {

      public:
        RandNormal() : mt_gen{std::random_device()()}, norm_dist{0.0, 1.0} {}
        ~RandNormal() {}
        double operator()() { return norm_dist(mt_gen); }

        std::mt19937_64 mt_gen;
        std::normal_distribution<double> norm_dist;
    };
    class Allocator {

      public:
        Allocator() {}
        ~Allocator() {}

        /*-----------------------Allocate and Release Arrays on Host and Device-----------------------*/

        template <typename T, typename... Ts>
        void allocateHostArrays(size_t dim1, size_t dim2, T**& hostArray, Ts**&... hostArrays) {

            hostArray = new T*[dim1]();
            hostArray[0] = new T[dim1 * dim2]();

            for (int i = 1; i < dim1; i++)
                hostArray[i] = hostArray[i - 1] + dim2;

            if constexpr (sizeof...(hostArrays) > 0)
                allocateHostArrays(dim1, dim2, hostArrays...);
        }
        template <typename T, typename... Ts>
        void allocateHostArrays(size_t dim1, size_t dim2, size_t dim3, T***& hostArray, Ts***&... hostArrays) {

            hostArray = new T**[dim1]();
            hostArray[0] = new T*[dim1 * dim2]();
            hostArray[0][0] = new T[dim1 * dim2 * dim3]();

            for (int i = 1; i < dim1; i++)
                hostArray[i] = hostArray[i - 1] + dim2;
            for (int i = 1; i < dim1 * dim2; i++)
                hostArray[0][i] = hostArray[0][i - 1] + dim3;

            if constexpr (sizeof...(hostArrays) > 0)
                allocateHostArrays(dim1, dim2, dim3, hostArrays...);
        }
        template <typename T, typename... Ts>
        void releaseHostArrays(T**& hostArray, Ts**&... hostArrays) {

            delete[] hostArray[0];
            delete[] hostArray;

            if constexpr (sizeof...(hostArrays) > 0)
                releaseHostArrays(hostArrays...);
        }
        template <typename T, typename... Ts>
        void releaseHostArrays(T***& hostArray, Ts***&... hostArrays) {

            delete[] hostArray[0][0];
            delete[] hostArray[0];
            delete[] hostArray;

            if constexpr (sizeof...(hostArrays) > 0)
                releaseHostArrays(hostArrays...);
        }

        template <typename T, typename... Ts>
        void allocateDeviceArrays(int localId, int devNums, size_t size, T**& devArray, Ts**&... devArrays) {

            devArray = new T*[devNums]();

            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaMalloc(reinterpret_cast<void**>(&devArray[i]), sizeof(T) * size));
                CUDACHECK(cudaMemsetAsync(devArray[i], 0, sizeof(T) * size, 0));
            }

            if constexpr (sizeof...(devArrays) > 0)
                allocateDeviceArrays(localId, devNums, size, devArrays...);
        }
        template <typename T, typename... Ts>
        void releaseDeviceArrays(int localId, int devNums, T**& devArray, Ts**&... devArrays) {

            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaFree(devArray[i]));
            }
            delete[] devArray;

            if constexpr (sizeof...(devArrays) > 0)
                releaseDeviceArrays(localId, devNums, devArrays...);
        }

        /*----------------------------Memory Copy Between Host and Device-----------------------------*/

        template <typename T, typename... Ts>
        void hostToDevice(size_t size, size_t devOffset, size_t hostOffset, T*& devArray, T*& hostArray,
                          Ts*&... devHostArrays) {

            CUDACHECK(
                cudaMemcpy(devArray + devOffset, hostArray + hostOffset, sizeof(T) * size, cudaMemcpyHostToDevice));
            if constexpr (sizeof...(devHostArrays) > 0)
                hostToDevice(size, devOffset, hostOffset, devHostArrays...);
        }
        template <typename T, typename... Ts>
        void deviceToHost(size_t size, size_t devOffset, size_t hostOffset, T*& devArray, T*& hostArray,
                          Ts*&... devHostArrays) {

            CUDACHECK(
                cudaMemcpy(hostArray + hostOffset, devArray + devOffset, sizeof(T) * size, cudaMemcpyDeviceToHost));
            if constexpr (sizeof...(devHostArrays) > 0)
                deviceToHost(size, devOffset, hostOffset, devHostArrays...);
        }

        /*--------------------------------Help Initialize Equilibrium---------------------------------*/

        template <typename T, typename... Ts>
        void binaryToHost(size_t offset, size_t dim1, size_t dim2, size_t dim3, std::vector<double>& binary,
                          T***& hostArray, Ts***&... hostArrays) {

            for (int i = 0; i < dim1; i++) {
                for (int j = 0; j < dim2; j++) {
                    for (int k = 0; k < dim3; k++)
                        hostArray[i][j][k] = binary[offset + i * dim2 * dim3 + j * dim3 + k];
                }
            }

            if constexpr (sizeof...(hostArrays) > 0)
                binaryToHost(offset + dim1 * dim2 * dim3, dim1, dim2, dim3, binary, hostArrays...);
        }
    };

    void setup() {

        /*-------------------------------------Output Directories-------------------------------------*/

        if (hostId == 0) {
            std::filesystem::create_directories(initialDir);
            std::filesystem::create_directories(finalDir);
        }

        /*-------------------------------------Memory Allocation--------------------------------------*/

        allocateHostMemory();
        allocateDeviceMemory();

        /*------------------------------MHD Equilibrium and Perturbation------------------------------*/

        loadMHDEquilibrium(inputDir + "/" + MHDEquilibrium);
        if constexpr (std::is_same_v<ifContinue, trueType>)
            loadMHDPerturbation(inputDir + "/MHDContinue_" + std::to_string(continueSteps) + ".bin");
        else
            computeMHDPerturbation<perturbLeftN, perturbRightN>(perturbRadialIndex, perturbWidth, perturbAmplitude,
                                                                initialDir);

        /*------------------------------------Input Files Snapshot------------------------------------*/

        if (hostId == 0) {
            namespace fs = std::filesystem;
            fs::copy_file(inputDir + "/" + MHDEquilibrium, finalDir + "/" + MHDEquilibrium,
                          fs::copy_options::overwrite_existing);
            if (fs::exists("src/cuGMEC_param.h"))
                fs::copy_file("src/cuGMEC_param.h", finalDir + "/cuGMEC_param.h", fs::copy_options::overwrite_existing);

            if constexpr (std::is_same_v<ifContinue, falseType> || continueSteps == 0) {
                fs::copy_file(inputDir + "/" + MHDEquilibrium, initialDir + "/" + MHDEquilibrium,
                              fs::copy_options::overwrite_existing);
            }
            if constexpr (std::is_same_v<ifContinue, trueType> && continueSteps == 0)
                fs::copy_file(inputDir + "/MHDContinue_0.bin", initialDir + "/MHDContinue_0.bin",
                              fs::copy_options::overwrite_existing);
        }

        /*-----------------------------Sparse Matrices on Collocated Grid-----------------------------*/

        compressCoefficient();
        computeSparseMatrix<Laplacian, trueType, trueType>();
        if constexpr (std::is_same_v<ifNablaPerp2A, trueType>)
            computeSparseMatrix<Resistive, trueType, trueType>();
        if constexpr (std::is_same_v<ifNablaPerp2Phi, trueType>)
            computeSparseMatrix<Perp2Phi, trueType, trueType>();
        if constexpr (std::is_same_v<ifNablaPerp2dNe, trueType>)
            computeSparseMatrix<Perp2dNe, trueType, trueType>();
        if constexpr (std::is_same_v<ifNablaPerp2dTe, trueType>)
            computeSparseMatrix<Perp2dTe, trueType, trueType>();
        if constexpr (std::is_same_v<ifNablaPerp2dP, trueType>)
            computeSparseMatrix<Perp2dP, trueType, trueType>();

        /*----------------------------------Phase-Space Diagnostics-----------------------------------*/

        if constexpr (std::is_same_v<::ifIon, trueType>)
            computePhaseSpaceRange<Ion>();
        if constexpr (std::is_same_v<::ifAlpha, trueType>)
            computePhaseSpaceRange<Alpha>();
        if constexpr (std::is_same_v<::ifBeam, trueType>)
            computePhaseSpaceRange<Beam>();

        if constexpr (std::is_same_v<ifContinue, falseType>) {

            if constexpr (std::is_same_v<ifOutputPhaseSpaceJacobian, trueType>) {
                if constexpr (std::is_same_v<::ifIon, trueType>)
                    computePhaseSpaceJacobian<Ion, gridE, gridPphi, gridLambda, ppcPhase>(initialDir);
                if constexpr (std::is_same_v<::ifAlpha, trueType>)
                    computePhaseSpaceJacobian<Alpha, gridE, gridPphi, gridLambda, ppcPhase>(initialDir);
                if constexpr (std::is_same_v<::ifBeam, trueType>)
                    computePhaseSpaceJacobian<Beam, gridE, gridPphi, gridLambda, ppcPhase>(initialDir);
            }

            if constexpr (std::is_same_v<ifOutputPitchSpaceJacobian, trueType>) {
                if constexpr (std::is_same_v<::ifIon, trueType>)
                    computePitchSpaceJacobian<Ion, gridVpara, gridVperp, ppcPitch>(initialDir);
                if constexpr (std::is_same_v<::ifAlpha, trueType>)
                    computePitchSpaceJacobian<Alpha, gridVpara, gridVperp, ppcPitch>(initialDir);
                if constexpr (std::is_same_v<::ifBeam, trueType>)
                    computePitchSpaceJacobian<Beam, gridVpara, gridVperp, ppcPitch>(initialDir);
            }

            if constexpr (std::is_same_v<ifOutputPhaseSpaceOrbit, trueType>) {

                auto diagPhaseOrbit = [&]<picType species, typename... Guards>(
                                          picReal**& d_mapping, picReal**& h_mapping, const std::string& mappingFile) {
                    if constexpr (allTrue<Guards...>) {
                        const char* displayName = "";
                        if constexpr (species == Ion)
                            displayName = "thermal ions";
                        if constexpr (species == Alpha)
                            displayName = "alpha particles";
                        if constexpr (species == Beam)
                            displayName = "beam particles";

                        loadPhaseSpaceMapping<species>(inputDir + "/" + mappingFile);
                        Allocator H2DAllocator;
                        for (int i = 0; i < devNums; i++) {
                            CUDACHECK(cudaSetDevice(localId * devNums + i));
                            H2DAllocator.hostToDevice(cellNx * qStride, 0, 0, d_pic1d[i], h_pic1d[0]);
                            if (NFP == 1)
                                H2DAllocator.hostToDevice(cellNy * cellNx * tileStride2D, 0, 0, d_pic2d[i], h_pic2d[0]);
                            else
                                H2DAllocator.hostToDevice(cellNy * cellNxz * tileStride3D, 0, 0, d_pic2d[i],
                                                          h_pic2d[0]);
                        }

                        if (hostId == 0)
                            std::cout << BOLDYELLOW << "Start: Compute equilibrium orbit of " << displayName << "."
                                      << RESET << std::endl;

                        for (int idx = 0; idx < 20000; idx++) {
                            for (int i = 0; i < devNums; i++) {
                                CUDACHECK(cudaSetDevice(localId * devNums + i));
                                PICDiagOrbit<1, species, picReal>
                                    <<<gridE * gridPphi * gridLambda * 2 / pptNums / PICBlockDimx, PICBlockDimx, 0,
                                       0>>>(d_pic1d[i], d_pic2d[i], d_mapping[i]);
                            }
                        }

                        if (hostId == 0) {
                            std::cout << BOLDGREEN << "Done." << RESET << std::endl;
                            std::cout << std::endl;
                        }
                        for (int i = 0; i < devNums; i++) {
                            CUDACHECK(cudaSetDevice(localId * devNums + i));
                            cudaMemcpy(h_mapping[i], d_mapping[i],
                                       sizeof(picReal) * gridE * gridPphi * gridLambda * 2 * 13,
                                       cudaMemcpyDeviceToHost);
                        }
                        computePhaseSpaceOrbit<species>(inputDir + "/" + mappingFile, initialDir);
                    }
                };

                diagPhaseOrbit.template operator()<Ion, ::ifIon>(d_IonPhaseSpaceMapping, h_IonPhaseSpaceMapping,
                                                                 IonPhaseSpaceMapping);
                diagPhaseOrbit.template operator()<Alpha, ::ifAlpha>(d_AlphaPhaseSpaceMapping, h_AlphaPhaseSpaceMapping,
                                                                     AlphaPhaseSpaceMapping);
                diagPhaseOrbit.template operator()<Beam, ::ifBeam>(d_BeamPhaseSpaceMapping, h_BeamPhaseSpaceMapping,
                                                                   BeamPhaseSpaceMapping);
            }
        }

        /*----------------------------------Particle Initialization-----------------------------------*/

        if constexpr (std::is_same_v<ifContinue, trueType>) {
            loadParticles(inputDir + "/PICContinue_" + std::to_string(continueSteps) + ".bin");
            if constexpr (continueSteps == 0) {
                if constexpr (std::is_same_v<::ifIon, trueType>)
                    computeEquilibriumPressure<Ion>(initialDir);
                if constexpr (std::is_same_v<::ifAlpha, trueType>)
                    computeEquilibriumPressure<Alpha>(initialDir);
                if constexpr (std::is_same_v<::ifBeam, trueType>)
                    computeEquilibriumPressure<Beam>(initialDir);
            }
        } else {
            if constexpr (std::is_same_v<::ifIon, trueType>) {
                loadParticles<Ion, IonType, IonSpace, IonVelocity>();
                computeEquilibriumPressure<Ion>(initialDir);
            }
            if constexpr (std::is_same_v<::ifAlpha, trueType>) {
                loadParticles<Alpha, AlphaType, AlphaSpace, AlphaVelocity>();
                computeEquilibriumPressure<Alpha>(initialDir);
            }
            if constexpr (std::is_same_v<::ifBeam, trueType>) {
                loadParticles<Beam, BeamType, BeamSpace, BeamVelocity>();
                computeEquilibriumPressure<Beam>(initialDir);
            }
        }

        if constexpr (std::is_same_v<ifContinue, falseType>) {

            if constexpr (std::is_same_v<ifOutputPhaseSpaceF0, trueType>) {
                if constexpr (std::is_same_v<::ifIon, trueType>)
                    computePhaseSpaceF0<Ion, IonType, IonSpace, IonVelocity, gridE, gridPphi, gridLambda, ppcPhase>(
                        initialDir);
                if constexpr (std::is_same_v<::ifAlpha, trueType>)
                    computePhaseSpaceF0<Alpha, AlphaType, AlphaSpace, AlphaVelocity, gridE, gridPphi, gridLambda,
                                        ppcPhase>(initialDir);
                if constexpr (std::is_same_v<::ifBeam, trueType>)
                    computePhaseSpaceF0<Beam, BeamType, BeamSpace, BeamVelocity, gridE, gridPphi, gridLambda, ppcPhase>(
                        initialDir);
            }

            if constexpr (std::is_same_v<ifOutputPitchSpaceF0, trueType>) {
                if constexpr (std::is_same_v<::ifIon, trueType>)
                    computePitchSpaceF0<Ion, IonType, IonSpace, IonVelocity, gridVpara, gridVperp, ppcPitch>(
                        initialDir);
                if constexpr (std::is_same_v<::ifAlpha, trueType>)
                    computePitchSpaceF0<Alpha, AlphaType, AlphaSpace, AlphaVelocity, gridVpara, gridVperp, ppcPitch>(
                        initialDir);
                if constexpr (std::is_same_v<::ifBeam, trueType>)
                    computePitchSpaceF0<Beam, BeamType, BeamSpace, BeamVelocity, gridVpara, gridVperp, ppcPitch>(
                        initialDir);
            }
        }

        /*----------------------------------Constant Symbols Upload-----------------------------------*/

        for (int i = 0; i < devNums; i++) {
            CUDACHECK(cudaSetDevice(localId * devNums + i));
            if constexpr (std::is_same_v<::ifIon, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::IonConst, &IonConst, sizeof(picReal)));
            if constexpr (std::is_same_v<::ifAlpha, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::AlphaConst, &AlphaConst, sizeof(picReal)));
            if constexpr (std::is_same_v<::ifBeam, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::BeamConst, &BeamConst, sizeof(picReal)));
            if constexpr (std::is_same_v<::ifIon, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::IonEPphiLambda, IonEPphiLambda, sizeof(IonEPphiLambda)));
            if constexpr (std::is_same_v<::ifAlpha, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::AlphaEPphiLambda, AlphaEPphiLambda, sizeof(AlphaEPphiLambda)));
            if constexpr (std::is_same_v<::ifBeam, trueType>)
                CUDACHECK(cudaMemcpyToSymbol(::BeamEPphiLambda, BeamEPphiLambda, sizeof(BeamEPphiLambda)));
        }

        /*-----------------------------------Host to Device Upload------------------------------------*/

        memcpyHostToDevice();
    }

    void allocateHostMemory() {

        logStart("Allocate host memory.");

        Allocator HostAllocator;

        /*-----------------------------------MHD Equilibrium on CPU-----------------------------------*/

        HostAllocator.allocateHostArrays(
            gridNx, gridNy, equilNz, q, q_px, psip, psip_px, Ni, Ni_px, Ti, Ti_px, Pi, Pi_px, Ne, Ne_px, Te, Te_px, Pe,
            Pe_px, Na, Na_px, Ta, Ta_px, Nb, Nb_px, Tb, Tb_px, B, B_px, B_py, B_pz, B_px2, B_pxy, B_pxz, B_py2, B_pyz,
            B_pz2, J, J_px, J_py, J_pz, Bny, Bny_px, Bny_py, Bny_pz, Va, Va_px, Va_py, Va_pz, Rho, Rho_px, Rho_py,
            Rho_pz, JpB, JpB_px, JpB_py, JpB_pz, R, R_px, R_py, R_pz, Z, Z_px, Z_py, Z_pz, gconxx, gconxx_px, gconxx_py,
            gconxx_pz, gconxy, gconxy_px, gconxy_py, gconxy_pz, gconyy, gconyy_px, gconyy_py, gconyy_pz, gconxz,
            gconxz_px, gconxz_py, gconxz_pz, gconyz, gconyz_px, gconyz_py, gconyz_pz, gconzz, gconzz_px, gconzz_py,
            gconzz_pz, gcovxx, gcovxx_px, gcovxx_py, gcovxx_pz, gcovxy, gcovxy_px, gcovxy_py, gcovxy_pz, gcovyy,
            gcovyy_px, gcovyy_py, gcovyy_pz, gcovxz, gcovxz_px, gcovxz_py, gcovxz_pz, gcovyz, gcovyz_px, gcovyz_py,
            gcovyz_pz, gcovzz, gcovzz_px, gcovzz_py, gcovzz_pz);

        HostAllocator.allocateHostArrays(
            gridNx, gridNyPlusGhost, equilNz, SFAconxx, SFAconxx_px, SFAconxx_py, SFAconxx_pz, SFAconxy, SFAconxy_px,
            SFAconxy_py, SFAconxy_pz, SFAconyy, SFAconyy_px, SFAconyy_py, SFAconyy_pz, SFAconxz, SFAconxz_px,
            SFAconxz_py, SFAconxz_pz, SFAconyz, SFAconyz_px, SFAconyz_py, SFAconyz_pz, SFAconzz, SFAconzz_px,
            SFAconzz_py, SFAconzz_pz, SFAcovxx, SFAcovxx_px, SFAcovxx_py, SFAcovxx_pz, SFAcovxy, SFAcovxy_px,
            SFAcovxy_py, SFAcovxy_pz, SFAcovyy, SFAcovyy_px, SFAcovyy_py, SFAcovyy_pz, SFAcovxz, SFAcovxz_px,
            SFAcovxz_py, SFAcovxz_pz, SFAcovyz, SFAcovyz_px, SFAcovyz_py, SFAcovyz_pz, SFAcovzz, SFAcovzz_px,
            SFAcovzz_py, SFAcovzz_pz);

        /*----------------------------------MHD Perturbation on CPU-----------------------------------*/

        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNx, h_qtheta);
        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNx, gridNz, h_w, h_A, h_dNe, h_dTe, h_dP, h_Phi, h_dJpB,
                                         h_dPe);

        /*-------------------------------Coefficient Compression on CPU-------------------------------*/

        /*---------------------------Linear---------------------------*/

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_A_w, h_A_px_w, h_A_py_w, h_A_pz_w, h_dJpB_w,
                                         h_dJpB_px_w, h_dJpB_py_w, h_dJpB_pz_w, h_dP_w, h_dP_px_w, h_dP_py_w, h_dP_pz_w,
                                         h_w_py_w, h_w_pz_w, h_w_Phi);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_Phi_w, h_Phi_px_w, h_Phi_pz_w, h_Phi_px2_w,
                                         h_Phi_pxz_w, h_Phi_pz2_w);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_A_resistive, h_A_px_resistive, h_A_pz_resistive,
                                         h_A_px2_resistive, h_A_pxz_resistive, h_A_pz2_resistive);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_F_perp2, h_F_px_perp2, h_F_pz_perp2, h_F_px2_perp2,
                                         h_F_pxz_perp2, h_F_pz2_perp2);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_A_dJpB, h_A_px_dJpB, h_A_pz_dJpB, h_A_px2_dJpB,
                                         h_A_pxz_dJpB, h_A_pz2_dJpB);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_Phi_A, h_Phi_px_A, h_Phi_py_A, h_Phi_pz_A, h_dNe_A,
                                         h_dNe_px_A, h_dNe_py_A, h_dNe_pz_A, h_A_A, h_A_px_A, h_A_py_A, h_A_pz_A);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_Phi_dNe, h_Phi_px_dNe, h_Phi_py_dNe, h_Phi_pz_dNe,
                                         h_dPe_dNe, h_dPe_px_dNe, h_dPe_py_dNe, h_dPe_pz_dNe, h_dJpB_dNe, h_dJpB_px_dNe,
                                         h_dJpB_py_dNe, h_dJpB_pz_dNe, h_A_dNe, h_A_px_dNe, h_A_py_dNe, h_A_pz_dNe);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_Phi_dTe, h_Phi_px_dTe, h_Phi_py_dTe, h_Phi_pz_dTe,
                                         h_dTe_dTe, h_dTe_px_dTe, h_dTe_py_dTe, h_dTe_pz_dTe, h_dNe_dTe, h_dNe_px_dTe,
                                         h_dNe_py_dTe, h_dNe_pz_dTe, h_Ne0, h_Te0, h_Ne0_px, h_Te0_px);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz, h_Phi_dP, h_Phi_px_dP, h_Phi_py_dP, h_Phi_pz_dP);

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 5, h_F2perp2);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 6, h_A2dJpB);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 5, h_Phi2w);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 10, h_wdPAdJpB2w);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 5, h_APhidNe2A);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 11, h_dPePhiAdJpB2dNe);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 6, h_PhidTedNe2dTe);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 3, h_Phi2dP);

        /*-------------------------Nonlinear--------------------------*/

        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 6, h_wPhi_w);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 9, h_AdJpB_w);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 9, h_PhiA_A, h_NeA_A);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 9, h_AdJpB_dNe, h_dNePhi_dNe);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 6, h_PhiTe_dTe);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 18, h_PhiTeA_dTe);
        HostAllocator.allocateHostArrays(gridNy, gridNx, equilNz * 9, h_dPPhi_dP);

        /*--------------------------------------Particle in Cell--------------------------------------*/

        if (ifIon) {

            HostAllocator.allocateHostArrays(devNums, (size_t)picDev, h_Ion_keys);
            HostAllocator.allocateHostArrays(devNums, (size_t)picDev * 7, h_Ion_values);
        }

        if (ifAlpha) {

            HostAllocator.allocateHostArrays(devNums, (size_t)picDev, h_Alpha_keys);
            HostAllocator.allocateHostArrays(devNums, (size_t)picDev * 7, h_Alpha_values);
        }

        if (ifBeam) {

            HostAllocator.allocateHostArrays(devNums, (size_t)picDev, h_Beam_keys);
            HostAllocator.allocateHostArrays(devNums, (size_t)picDev * 7, h_Beam_values);
        }

        HostAllocator.allocateHostArrays(cellNx, qStride, h_pic1d);
        if (NFP == 1)
            HostAllocator.allocateHostArrays(cellNy * cellNx, tileStride2D, h_pic2d);
        else
            HostAllocator.allocateHostArrays(cellNy * cellNxz, tileStride3D, h_pic2d);
        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNx * gridNzPlusGhost * 8, h_pic3d);

        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNx, gridNz, h_globalPi, h_globalPa, h_globalPb,
                                         h_globalNi, h_globalNa, h_globalNb);

        /*-------------------------------------Diagnostic on CPU--------------------------------------*/

        const size_t diagLen = (size_t)(totalSteps / diagSteps + 1) * gridNx;
        const size_t diagLenN = diagLen * (rightN - leftN + 1);

        h_amplitude.resize(diagLenN);
        h_modeReal.resize(diagLenN);
        h_modeImag.resize(diagLenN);
        h_frequency.resize(diagLen);
        h_shearing.resize(diagLen);
        h_Epara.resize(diagLen);
        h_EparaES.resize(diagLen);
        h_MaxwellDrive.resize(diagLen);
        h_ReynoldsDrive.resize(diagLen);
        h_dwdtTotal.resize(diagLen);
        h_IonDensity.resize(diagLen);
        h_AlphaDensity.resize(diagLen);
        h_BeamDensity.resize(diagLen);
        h_IonDiffusivity.resize(diagLenN);
        h_AlphaDiffusivity.resize(diagLenN);
        h_BeamDiffusivity.resize(diagLenN);

        /*------------------------------------Output Totals on CPU------------------------------------*/

        const size_t outputLen = (size_t)(totalSteps / outputSteps + 1) * gridNy * gridNxz;

        h_totalPhi.resize(outputLen);
        h_totalA.resize(outputLen);
        h_totaldNe.resize(outputLen);
        h_totaldTe.resize(outputLen);
        h_totaldP.resize(outputLen);
        h_totaldPi.resize(outputLen);
        h_totaldPa.resize(outputLen);
        h_totaldPb.resize(outputLen);

        const size_t phaseDeltaFLen = (size_t)(totalSteps / outputSteps + 1) * gridE * gridPphi * gridLambda;

        h_IonPhaseDeltaF.resize(phaseDeltaFLen);
        h_AlphaPhaseDeltaF.resize(phaseDeltaFLen);
        h_BeamPhaseDeltaF.resize(phaseDeltaFLen);

        const size_t phasePowerLen =
            (size_t)(totalSteps / outputSteps + 1) * (rightN - leftN + 1) * gridE * gridPphi * gridLambda;

        h_IonPhasePower.resize(phasePowerLen);
        h_AlphaPhasePower.resize(phasePowerLen);
        h_BeamPhasePower.resize(phasePowerLen);

        const size_t pitchDeltaFLen = (size_t)(totalSteps / outputSteps + 1) * gridVpara * gridVperp;

        h_IonPitchDeltaF.resize(pitchDeltaFLen);
        h_AlphaPitchDeltaF.resize(pitchDeltaFLen);
        h_BeamPitchDeltaF.resize(pitchDeltaFLen);

        const size_t pitchPowerLen =
            (size_t)(totalSteps / outputSteps + 1) * (rightN - leftN + 1) * gridVpara * gridVperp;

        h_IonPitchPower.resize(pitchPowerLen);
        h_AlphaPitchPower.resize(pitchPowerLen);
        h_BeamPitchPower.resize(pitchPowerLen);

        /*-------------------------------------CUB Storage Bytes--------------------------------------*/

        d_Ion_storage_bytes.resize(devNums);
        d_Alpha_storage_bytes.resize(devNums);
        d_Beam_storage_bytes.resize(devNums);

        /*-----------------------------cuFFT Plan Handle / Event Vectors------------------------------*/

        d_nPlanR2Cs.resize(devNums);
        d_nPlanC2Rs.resize(devNums);
        d_mPlanC2Cs.resize(devNums);
        startEvents.resize(devNums);
        endEvents.resize(devNums);
        elapsedTime.resize(devNums);

        if (hostId == 0) {
            logDone();
        }
    }
    void releaseHostMemory() {

        logStart("Release host memory.");

        Allocator HostAllocator;

        /*-----------------------------------MHD Equilibrium on CPU-----------------------------------*/

        HostAllocator.releaseHostArrays(
            q, q_px, psip, psip_px, Ni, Ni_px, Ti, Ti_px, Pi, Pi_px, Ne, Ne_px, Te, Te_px, Pe, Pe_px, Na, Na_px, Ta,
            Ta_px, Nb, Nb_px, Tb, Tb_px, B, B_px, B_py, B_pz, B_px2, B_pxy, B_pxz, B_py2, B_pyz, B_pz2, J, J_px, J_py,
            J_pz, Bny, Bny_px, Bny_py, Bny_pz, Va, Va_px, Va_py, Va_pz, Rho, Rho_px, Rho_py, Rho_pz, JpB, JpB_px,
            JpB_py, JpB_pz, R, R_px, R_py, R_pz, Z, Z_px, Z_py, Z_pz, gconxx, gconxx_px, gconxx_py, gconxx_pz, gconxy,
            gconxy_px, gconxy_py, gconxy_pz, gconyy, gconyy_px, gconyy_py, gconyy_pz, gconxz, gconxz_px, gconxz_py,
            gconxz_pz, gconyz, gconyz_px, gconyz_py, gconyz_pz, gconzz, gconzz_px, gconzz_py, gconzz_pz, gcovxx,
            gcovxx_px, gcovxx_py, gcovxx_pz, gcovxy, gcovxy_px, gcovxy_py, gcovxy_pz, gcovyy, gcovyy_px, gcovyy_py,
            gcovyy_pz, gcovxz, gcovxz_px, gcovxz_py, gcovxz_pz, gcovyz, gcovyz_px, gcovyz_py, gcovyz_pz, gcovzz,
            gcovzz_px, gcovzz_py, gcovzz_pz);

        HostAllocator.releaseHostArrays(
            SFAconxx, SFAconxx_px, SFAconxx_py, SFAconxx_pz, SFAconxy, SFAconxy_px, SFAconxy_py, SFAconxy_pz, SFAconyy,
            SFAconyy_px, SFAconyy_py, SFAconyy_pz, SFAconxz, SFAconxz_px, SFAconxz_py, SFAconxz_pz, SFAconyz,
            SFAconyz_px, SFAconyz_py, SFAconyz_pz, SFAconzz, SFAconzz_px, SFAconzz_py, SFAconzz_pz, SFAcovxx,
            SFAcovxx_px, SFAcovxx_py, SFAcovxx_pz, SFAcovxy, SFAcovxy_px, SFAcovxy_py, SFAcovxy_pz, SFAcovyy,
            SFAcovyy_px, SFAcovyy_py, SFAcovyy_pz, SFAcovxz, SFAcovxz_px, SFAcovxz_py, SFAcovxz_pz, SFAcovyz,
            SFAcovyz_px, SFAcovyz_py, SFAcovyz_pz, SFAcovzz, SFAcovzz_px, SFAcovzz_py, SFAcovzz_pz);

        /*----------------------------------MHD Perturbation on CPU-----------------------------------*/

        HostAllocator.releaseHostArrays(h_qtheta);
        HostAllocator.releaseHostArrays(h_w, h_A, h_dNe, h_dTe, h_dP, h_Phi, h_dJpB, h_dPe);

        /*-------------------------------Coefficient Compression on CPU-------------------------------*/

        /*---------------------------Linear---------------------------*/

        HostAllocator.releaseHostArrays(h_A_w, h_A_px_w, h_A_py_w, h_A_pz_w, h_dJpB_w, h_dJpB_px_w, h_dJpB_py_w,
                                        h_dJpB_pz_w, h_dP_w, h_dP_px_w, h_dP_py_w, h_dP_pz_w, h_w_py_w, h_w_pz_w,
                                        h_w_Phi);

        HostAllocator.releaseHostArrays(h_Phi_w, h_Phi_px_w, h_Phi_pz_w, h_Phi_px2_w, h_Phi_pxz_w, h_Phi_pz2_w);

        HostAllocator.releaseHostArrays(h_A_resistive, h_A_px_resistive, h_A_pz_resistive, h_A_px2_resistive,
                                        h_A_pxz_resistive, h_A_pz2_resistive);

        HostAllocator.releaseHostArrays(h_F_perp2, h_F_px_perp2, h_F_pz_perp2, h_F_px2_perp2, h_F_pxz_perp2,
                                        h_F_pz2_perp2);

        HostAllocator.releaseHostArrays(h_A_dJpB, h_A_px_dJpB, h_A_pz_dJpB, h_A_px2_dJpB, h_A_pxz_dJpB, h_A_pz2_dJpB);

        HostAllocator.releaseHostArrays(h_Phi_A, h_Phi_px_A, h_Phi_py_A, h_Phi_pz_A, h_dNe_A, h_dNe_px_A, h_dNe_py_A,
                                        h_dNe_pz_A, h_A_A, h_A_px_A, h_A_py_A, h_A_pz_A);

        HostAllocator.releaseHostArrays(h_Phi_dNe, h_Phi_px_dNe, h_Phi_py_dNe, h_Phi_pz_dNe, h_dPe_dNe, h_dPe_px_dNe,
                                        h_dPe_py_dNe, h_dPe_pz_dNe, h_dJpB_dNe, h_dJpB_px_dNe, h_dJpB_py_dNe,
                                        h_dJpB_pz_dNe, h_A_dNe, h_A_px_dNe, h_A_py_dNe, h_A_pz_dNe);

        HostAllocator.releaseHostArrays(h_Phi_dTe, h_Phi_px_dTe, h_Phi_py_dTe, h_Phi_pz_dTe, h_dTe_dTe, h_dTe_px_dTe,
                                        h_dTe_py_dTe, h_dTe_pz_dTe, h_dNe_dTe, h_dNe_px_dTe, h_dNe_py_dTe, h_dNe_pz_dTe,
                                        h_Ne0, h_Te0, h_Ne0_px, h_Te0_px);

        HostAllocator.releaseHostArrays(h_Phi_dP, h_Phi_px_dP, h_Phi_py_dP, h_Phi_pz_dP);

        HostAllocator.releaseHostArrays(h_F2perp2);
        HostAllocator.releaseHostArrays(h_A2dJpB);
        HostAllocator.releaseHostArrays(h_Phi2w);
        HostAllocator.releaseHostArrays(h_wdPAdJpB2w);
        HostAllocator.releaseHostArrays(h_APhidNe2A);
        HostAllocator.releaseHostArrays(h_dPePhiAdJpB2dNe);
        HostAllocator.releaseHostArrays(h_PhidTedNe2dTe);
        HostAllocator.releaseHostArrays(h_Phi2dP);

        /*-------------------------Nonlinear--------------------------*/

        HostAllocator.releaseHostArrays(h_wPhi_w, h_AdJpB_w, h_PhiA_A, h_NeA_A, h_AdJpB_dNe, h_dNePhi_dNe, h_PhiTe_dTe,
                                        h_PhiTeA_dTe, h_dPPhi_dP);

        /*--------------------------------------Particle in Cell--------------------------------------*/

        if (ifIon) {

            HostAllocator.releaseHostArrays(h_Ion_keys);
            HostAllocator.releaseHostArrays(h_Ion_values);
        }

        if (ifAlpha) {

            HostAllocator.releaseHostArrays(h_Alpha_keys);
            HostAllocator.releaseHostArrays(h_Alpha_values);
        }

        if (ifBeam) {

            HostAllocator.releaseHostArrays(h_Beam_keys);
            HostAllocator.releaseHostArrays(h_Beam_values);
        }

        HostAllocator.releaseHostArrays(h_pic1d, h_pic2d, h_pic3d);
        HostAllocator.releaseHostArrays(h_globalPi, h_globalPa, h_globalPb, h_globalNi, h_globalNa, h_globalNb);

        if (hostId == 0) {
            logDone();
        }
    }
    void allocateDeviceMemory() {

        logStart("Allocate device memory.");

        Allocator DeviceAllocator;

        /*----------------------------------MHD Perturbation on GPU-----------------------------------*/

        DeviceAllocator.allocateDeviceArrays(localId, devNums, (devNy + 2 * gridGhost) * gridNx, d_qtheta);

        DeviceAllocator.allocateDeviceArrays(localId, devNums, gridNy * gridNxz, d_w, d_A, d_dNe, d_dTe, d_dP, d_Phi,
                                             d_dJpB, d_dPe);

        DeviceAllocator.allocateDeviceArrays(
            localId, devNums, (devNy + 2 * gridGhost) * gridNxz, d_w_beg, d_w_midl, d_w_midr, d_w_end, d_A_beg,
            d_A_midl, d_A_midr, d_A_end, d_dNe_beg, d_dNe_midl, d_dNe_midr, d_dNe_end, d_dTe_beg, d_dTe_midl,
            d_dTe_midr, d_dTe_end, d_dP_beg, d_dP_midl, d_dP_midr, d_dP_end, d_Phi_midl, d_Phi_midr, d_dJpB_midl,
            d_dJpB_midr, d_dPe_midl, d_dPe_midr, d_dPi_midl, d_dPi_midr, d_dPa_midl, d_dPa_midr, d_dPb_midl, d_dPb_midr,
            d_dNi_midl, d_dNi_midr, d_dNa_midl, d_dNa_midr, d_dNb_midl, d_dNb_midr, d_Apt_midl, d_Apt_midr);

        /*-------------------------------Coefficient Compression on GPU-------------------------------*/

        /*---------------------------Linear---------------------------*/

        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz, d_Ne0, d_Te0, d_Ne0_px,
                                             d_Te0_px);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz, d_w2Phi);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 5, d_Phi2w);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 6, d_A2dJpB);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 10, d_wdPAdJpB2w);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 5, d_APhidNe2A);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 11, d_dPePhiAdJpB2dNe);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 6, d_PhidTedNe2dTe);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 3, d_Phi2dP);

        /*-------------------------Nonlinear--------------------------*/

        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 6, d_wPhi_w);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 9, d_AdJpB_w);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 9, d_PhiA_A, d_NeA_A);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 9, d_AdJpB_dNe, d_dNePhi_dNe);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 6, d_PhiTe_dTe);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 18, d_PhiTeA_dTe);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * gridNx * equilNz * 9, d_dPPhi_dP);

        /*--------------------------------------Particle in Cell--------------------------------------*/

        if (ifIon) {

            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Ion_keys_in, d_Ion_keys_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Ion_sort_ids_in,
                                                 d_Ion_sort_ids_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev * 7, d_Ion_values_in,
                                                 d_Ion_values_out);
        }

        if (ifAlpha) {

            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Alpha_keys_in, d_Alpha_keys_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Alpha_sort_ids_in,
                                                 d_Alpha_sort_ids_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev * 7, d_Alpha_values_in,
                                                 d_Alpha_values_out);
        }

        if (ifBeam) {

            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Beam_keys_in, d_Beam_keys_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev, d_Beam_sort_ids_in,
                                                 d_Beam_sort_ids_out);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picDev * 7, d_Beam_values_in,
                                                 d_Beam_values_out);
        }

        DeviceAllocator.allocateDeviceArrays(localId, devNums, cellNx * qStride, d_pic1d);
        if (NFP == 1)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, cellNy * cellNx * tileStride2D, d_pic2d);
        else
            DeviceAllocator.allocateDeviceArrays(localId, devNums, cellNy * cellNxz * tileStride3D, d_pic2d);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, gridNyPlusGhost * gridNx * gridNzPlusGhost * 8, d_pic3d);

        DeviceAllocator.allocateDeviceArrays(localId, devNums, gridNyPlusGhost * gridNxz, d_globalA, d_globalPhi,
                                             d_globalApt);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)depositBufferNums * gridNyPlusGhost * gridNxz,
                                             d_globalPi, d_globalPa, d_globalPb, d_globalNi, d_globalNa, d_globalNb);

        /*-------------------------------------Diagnostic on GPU--------------------------------------*/

        if constexpr (std::is_same_v<::ifDiagAmplitude, trueType>) {
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_amplitude.size(), d_amplitude);
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_modeReal.size(), d_modeReal, d_modeImag);
        }

        if constexpr (std::is_same_v<::ifDiagFrequency, trueType>)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_frequency.size(), d_frequency);

        if constexpr (std::is_same_v<::ifDiagShearing, trueType>)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_shearing.size(), d_shearing);

        if constexpr (std::is_same_v<::ifDiagEparallel, trueType>)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_Epara.size(), d_Epara, d_EparaES);

        if constexpr (std::is_same_v<::ifDiagZFDrive, trueType>) {
            DeviceAllocator.allocateDeviceArrays(localId, devNums, h_MaxwellDrive.size(), d_MaxwellDrive,
                                                 d_ReynoldsDrive, d_dwdtTotal);
        }

        DeviceAllocator.allocateDeviceArrays(localId, devNums, (devNy + 2 * gridGhost) * gridNxz, d_Maxwell,
                                             d_Reynolds);

        if constexpr (std::is_same_v<::ifDiagDensity, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonDensity.size(), d_IonDensity);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaDensity.size(), d_AlphaDensity);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamDensity.size(), d_BeamDensity);
        }

        if constexpr (std::is_same_v<::ifDiagDiffusivity, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonDiffusivity.size(), d_IonDiffusivity);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaDiffusivity.size(), d_AlphaDiffusivity);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamDiffusivity.size(), d_BeamDiffusivity);
        }

        DeviceAllocator.allocateDeviceArrays(localId, devNums, 1, d_NANFlag);

        /*------------------------------------Output Totals on GPU------------------------------------*/

        const size_t outputTotalSize = h_totalPhi.size();
        if (ifOutputPhi)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totalPhi);
        if (ifOutputA)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totalA);
        if (ifOutputdNe)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldNe);
        if (ifOutputdTe)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldTe);
        if (ifOutputdP)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldP);
        if (ifOutputdPi)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldPi);
        if (ifOutputdPa)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldPa);
        if (ifOutputdPb)
            DeviceAllocator.allocateDeviceArrays(localId, devNums, outputTotalSize, d_totaldPb);

        if constexpr (std::is_same_v<ifOutputPhaseSpaceDeltaF, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonPhaseDeltaF.size(), d_IonPhaseDeltaF);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaPhaseDeltaF.size(), d_AlphaPhaseDeltaF);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamPhaseDeltaF.size(), d_BeamPhaseDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPhaseSpacePower, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonPhasePower.size(), d_IonPhasePower);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaPhasePower.size(), d_AlphaPhasePower);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamPhasePower.size(), d_BeamPhasePower);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpaceDeltaF, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonPitchDeltaF.size(), d_IonPitchDeltaF);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaPitchDeltaF.size(), d_AlphaPitchDeltaF);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamPitchDeltaF.size(), d_BeamPitchDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpacePower, trueType>) {
            if (ifIon)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_IonPitchPower.size(), d_IonPitchPower);
            if (ifAlpha)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_AlphaPitchPower.size(), d_AlphaPitchPower);
            if (ifBeam)
                DeviceAllocator.allocateDeviceArrays(localId, devNums, h_BeamPitchPower.size(), d_BeamPitchPower);
        }

        /*--------------------------------Select Mode NM Buffer on GPU--------------------------------*/

        const size_t nmLocalSize = (size_t)devNy * gridNx;
        const size_t nmGlobalSize = (size_t)(gridNy + 2 * gridGhost) * gridNx;
        const size_t nmRefinedSize = (size_t)refinedNy * gridNx;

        DeviceAllocator.allocateDeviceArrays(localId, devNums, nmLocalSize, d_nmLocal);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, nmGlobalSize, d_nmGlobal);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, nmRefinedSize, d_nmRefined);

        /*------------------------------cuFFT Plan and Frequency Buffer-------------------------------*/

        for (int i = 0; i < devNums; i++) {
            CUDACHECK(cudaSetDevice(localId * devNums + i));
            if constexpr (std::is_same_v<mhdReal, double>) {
                CUFFTCHECK(cufftPlan1d(&d_nPlanR2Cs[i], nFFTTimeSize, CUFFT_D2Z, nFFTBatchSize));
                CUFFTCHECK(cufftPlan1d(&d_nPlanC2Rs[i], nFFTTimeSize, CUFFT_Z2D, nFFTBatchSize));
                CUFFTCHECK(cufftPlan1d(&d_mPlanC2Cs[i], mFFTTimeSize, CUFFT_Z2Z, gridNx));
            } else {
                CUFFTCHECK(cufftPlan1d(&d_nPlanR2Cs[i], nFFTTimeSize, CUFFT_R2C, nFFTBatchSize));
                CUFFTCHECK(cufftPlan1d(&d_nPlanC2Rs[i], nFFTTimeSize, CUFFT_C2R, nFFTBatchSize));
                CUFFTCHECK(cufftPlan1d(&d_mPlanC2Cs[i], mFFTTimeSize, CUFFT_C2C, gridNx));
            }
            CUFFTCHECK(cufftSetStream(d_nPlanR2Cs[i], 0));
            CUFFTCHECK(cufftSetStream(d_nPlanC2Rs[i], 0));
            CUFFTCHECK(cufftSetStream(d_mPlanC2Cs[i], 0));
        }

        if constexpr (std::is_same_v<mhdReal, double>) {
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)nFFTBatchSize * nFFTFreqSize, d_nFreqd);
        } else {
            DeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)nFFTBatchSize * nFFTFreqSize, d_nFreqf);
        }

        /*------------------------------------CUB Radix Sort Outer------------------------------------*/

        d_Ion_storage = new void*[devNums]();
        d_Alpha_storage = new void*[devNums]();
        d_Beam_storage = new void*[devNums]();

        /*----------------------------------------CUDA Events-----------------------------------------*/

        for (int i = 0; i < devNums; i++) {
            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUDACHECK(cudaEventCreate(&startEvents[i]));
            CUDACHECK(cudaEventCreate(&endEvents[i]));
        }

        if (hostId == 0) {
            size_t avail, total, used;
            CUDACHECK(cudaSetDevice(localId * devNums));
            CUDACHECK(cudaMemGetInfo(&avail, &total));
            used = total - avail;
            std::cout << BOLDYELLOW << "Device memory used: " << (double)used / 1024 / 1024 / 1024 << " GB." << RESET
                      << std::endl;
        }

        if (hostId == 0) {
            logDone();
        }
    }
    void releaseDeviceMemory() {

        logStart("Release device memory.");

        Allocator DeviceAllocator;

        /*----------------------------------MHD Perturbation on GPU-----------------------------------*/

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_qtheta);

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_w, d_A, d_dNe, d_dTe, d_dP, d_Phi, d_dJpB, d_dPe);

        DeviceAllocator.releaseDeviceArrays(
            localId, devNums, d_w_beg, d_w_midl, d_w_midr, d_w_end, d_A_beg, d_A_midl, d_A_midr, d_A_end, d_dNe_beg,
            d_dNe_midl, d_dNe_midr, d_dNe_end, d_dTe_beg, d_dTe_midl, d_dTe_midr, d_dTe_end, d_dP_beg, d_dP_midl,
            d_dP_midr, d_dP_end, d_Phi_midl, d_Phi_midr, d_dJpB_midl, d_dJpB_midr, d_dPe_midl, d_dPe_midr, d_dPi_midl,
            d_dPi_midr, d_dPa_midl, d_dPa_midr, d_dPb_midl, d_dPb_midr, d_dNi_midl, d_dNi_midr, d_dNa_midl, d_dNa_midr,
            d_dNb_midl, d_dNb_midr, d_Apt_midl, d_Apt_midr);

        /*-------------------------------Coefficient Compression on GPU-------------------------------*/

        /*---------------------------Linear---------------------------*/

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Ne0, d_Te0, d_Ne0_px, d_Te0_px);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_w2Phi);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Phi2w);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_A2dJpB);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_wdPAdJpB2w);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_APhidNe2A);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_dPePhiAdJpB2dNe);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_PhidTedNe2dTe);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Phi2dP);

        /*-------------------------Nonlinear--------------------------*/

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_wPhi_w, d_AdJpB_w, d_PhiA_A, d_NeA_A, d_AdJpB_dNe,
                                            d_dNePhi_dNe, d_PhiTe_dTe, d_PhiTeA_dTe, d_dPPhi_dP);

        /*-----------------------------------Inverse Matrix on GPU------------------------------------*/

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_laplacianCsrR, d_laplacianCsrC, d_laplacianCsrV);

        if (nablaPerp2A.enable)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_resistiveCsrR, d_resistiveCsrC, d_resistiveCsrV);
        if (nablaPerp2Phi.enable)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_PhiCsrR, d_PhiCsrC, d_PhiCsrV);
        if (nablaPerp2dNe.enable)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_dNeCsrR, d_dNeCsrC, d_dNeCsrV);
        if (nablaPerp2dTe.enable)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_dTeCsrR, d_dTeCsrC, d_dTeCsrV);
        if (nablaPerp2dP.enable)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_dPCsrR, d_dPCsrC, d_dPCsrV);

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));

            for (int j = 0; j < devNy; j++) {

                CUDSSCHECK(cudssConfigDestroy(laplacianConfigs[i][j]));
                CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], laplacianDatas[i][j]));
                CUDSSCHECK(cudssMatrixDestroy(laplacianAs[i][j]));
                CUDSSCHECK(cudssMatrixDestroy(laplacianXs[i][j]));
                CUDSSCHECK(cudssMatrixDestroy(laplacianBs[i][j]));

                if (nablaPerp2A.enable) {

                    CUDSSCHECK(cudssConfigDestroy(resistiveConfigs[i][j]));
                    CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], resistiveDatas[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(resistiveAs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(resistiveXs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(resistiveBs[i][j]));
                }

                if (nablaPerp2Phi.enable) {

                    CUDSSCHECK(cudssConfigDestroy(PhiConfigs[i][j]));
                    CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], PhiDatas[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(PhiAs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(PhiXs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(PhiBs[i][j]));
                }

                if (nablaPerp2dNe.enable) {

                    CUDSSCHECK(cudssConfigDestroy(dNeConfigs[i][j]));
                    CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], dNeDatas[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dNeAs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dNeXs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dNeBs[i][j]));
                }

                if (nablaPerp2dTe.enable) {

                    CUDSSCHECK(cudssConfigDestroy(dTeConfigs[i][j]));
                    CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], dTeDatas[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dTeAs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dTeXs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dTeBs[i][j]));
                }

                if (nablaPerp2dP.enable) {

                    CUDSSCHECK(cudssConfigDestroy(dPConfigs[i][j]));
                    CUDSSCHECK(cudssDataDestroy(cudssHandles[i][j], dPDatas[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dPAs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dPXs[i][j]));
                    CUDSSCHECK(cudssMatrixDestroy(dPBs[i][j]));
                }

                CUDSSCHECK(cudssDestroy(cudssHandles[i][j]));
                CUDACHECK(cudaStreamDestroy(cudaStreams[i][j]));
            }
        }

        /*--------------------------------------Particle in Cell--------------------------------------*/

        if (ifIon) {

            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Ion_keys_in, d_Ion_keys_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Ion_sort_ids_in, d_Ion_sort_ids_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Ion_values_in, d_Ion_values_out);
        }

        if (ifAlpha) {

            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Alpha_keys_in, d_Alpha_keys_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Alpha_sort_ids_in, d_Alpha_sort_ids_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Alpha_values_in, d_Alpha_values_out);
        }

        if (ifBeam) {

            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Beam_keys_in, d_Beam_keys_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Beam_sort_ids_in, d_Beam_sort_ids_out);
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Beam_values_in, d_Beam_values_out);
        }

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_pic1d, d_pic2d, d_pic3d);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_globalA, d_globalPhi, d_globalApt, d_globalPi,
                                            d_globalPa, d_globalPb, d_globalNi, d_globalNa, d_globalNb);

        /*-------------------------------------Diagnostic on GPU--------------------------------------*/

        if constexpr (std::is_same_v<::ifDiagAmplitude, trueType>)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_amplitude, d_modeReal, d_modeImag);

        if constexpr (std::is_same_v<::ifDiagFrequency, trueType>)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_frequency);

        if constexpr (std::is_same_v<::ifDiagShearing, trueType>)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_shearing);

        if constexpr (std::is_same_v<::ifDiagEparallel, trueType>)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Epara, d_EparaES);

        if constexpr (std::is_same_v<::ifDiagZFDrive, trueType>) {
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_MaxwellDrive, d_ReynoldsDrive, d_dwdtTotal);
        }

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_Maxwell, d_Reynolds);

        if constexpr (std::is_same_v<::ifDiagDensity, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonDensity);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaDensity);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamDensity);
        }

        if constexpr (std::is_same_v<::ifDiagDiffusivity, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonDiffusivity);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaDiffusivity);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamDiffusivity);
        }

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_NANFlag);

        /*------------------------------------Output Totals on GPU------------------------------------*/

        if (ifOutputPhi)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totalPhi);
        if (ifOutputA)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totalA);
        if (ifOutputdNe)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldNe);
        if (ifOutputdTe)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldTe);
        if (ifOutputdP)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldP);
        if (ifOutputdPi)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldPi);
        if (ifOutputdPa)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldPa);
        if (ifOutputdPb)
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_totaldPb);

        if constexpr (std::is_same_v<ifOutputPhaseSpaceDeltaF, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonPhaseDeltaF);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaPhaseDeltaF);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamPhaseDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPhaseSpacePower, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonPhasePower);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaPhasePower);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamPhasePower);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpaceDeltaF, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonPitchDeltaF);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaPitchDeltaF);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamPitchDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpacePower, trueType>) {
            if (ifIon)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonPitchPower);
            if (ifAlpha)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaPitchPower);
            if (ifBeam)
                DeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamPitchPower);
        }

        /*--------------------------------Select Mode NM Buffer on GPU--------------------------------*/

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_nmLocal);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_nmGlobal);
        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_nmRefined);

        /*------------------------------cuFFT Plan and Frequency Buffer-------------------------------*/

        if constexpr (std::is_same_v<mhdReal, double>) {
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_nFreqd);
        } else {
            DeviceAllocator.releaseDeviceArrays(localId, devNums, d_nFreqf);
        }

        for (int i = 0; i < devNums; i++) {
            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUFFTCHECK(cufftDestroy(d_nPlanR2Cs[i]));
            CUFFTCHECK(cufftDestroy(d_nPlanC2Rs[i]));
            CUFFTCHECK(cufftDestroy(d_mPlanC2Cs[i]));
        }

        /*---------------------------------------CUB Radix Sort---------------------------------------*/

        if (ifIon) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaFree(d_Ion_storage[i]));
            }
        }
        if (ifAlpha) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaFree(d_Alpha_storage[i]));
            }
        }
        if (ifBeam) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaFree(d_Beam_storage[i]));
            }
        }
        delete[] d_Ion_storage;
        delete[] d_Alpha_storage;
        delete[] d_Beam_storage;

        /*----------------------------------------CUDA Events-----------------------------------------*/

        for (int i = 0; i < devNums; i++) {
            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUDACHECK(cudaEventDestroy(startEvents[i]));
            CUDACHECK(cudaEventDestroy(endEvents[i]));
        }

        if (hostId == 0) {
            logDone();
        }
    }
    void memcpyHostToDevice() {

        logStart("Memory copy from host to device.");

        Allocator H2DAllocator;

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));

            H2DAllocator.hostToDevice((devNy + 2 * gridGhost) * gridNx, 0, (hostId * hostNy + i * devNy) * gridNx,
                                      d_qtheta[i], h_qtheta[0]);

            /*-------------------------------------------Linear-------------------------------------------*/

            /*------------Equilibrium Density and Temperature-------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz, 0, (hostId * hostNy + i * devNy) * gridNx * equilNz,
                                      d_Ne0[i], h_Ne0[0][0], d_Te0[i], h_Te0[0][0], d_Ne0_px[i], h_Ne0_px[0][0],
                                      d_Te0_px[i], h_Te0_px[0][0]);

            /*--------------------------wAdNedTe--------------------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz, 0, (hostId * hostNy + i * devNy) * gridNx * equilNz,
                                      d_w2Phi[i], h_w_Phi[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 5, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 5, d_Phi2w[i], h_Phi2w[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 6, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 6, d_A2dJpB[i],
                                      h_A2dJpB[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 10, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 10, d_wdPAdJpB2w[i],
                                      h_wdPAdJpB2w[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 5, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 5, d_APhidNe2A[i],
                                      h_APhidNe2A[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 11, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 11, d_dPePhiAdJpB2dNe[i],
                                      h_dPePhiAdJpB2dNe[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 6, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 6, d_PhidTedNe2dTe[i],
                                      h_PhidTedNe2dTe[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 3, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 3, d_Phi2dP[i],
                                      h_Phi2dP[0][0]);

            /*-----------------------------------------Nonlinear------------------------------------------*/

            /*-------------------------Vorticity--------------------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 6, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 6, d_wPhi_w[i],
                                      h_wPhi_w[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 9, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 9, d_AdJpB_w[i],
                                      h_AdJpB_w[0][0]);

            /*------------Perturbed Parallel Vector Potential-------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 9, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 9, d_PhiA_A[i], h_PhiA_A[0][0],
                                      d_NeA_A[i], h_NeA_A[0][0]);

            /*---------------------Perturbed Density----------------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 9, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 9, d_AdJpB_dNe[i],
                                      h_AdJpB_dNe[0][0], d_dNePhi_dNe[i], h_dNePhi_dNe[0][0]);

            /*-------------------Perturbed Temperature--------------------*/

            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 6, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 6, d_PhiTe_dTe[i],
                                      h_PhiTe_dTe[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 18, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 18, d_PhiTeA_dTe[i],
                                      h_PhiTeA_dTe[0][0]);
            H2DAllocator.hostToDevice(devNy * gridNx * equilNz * 9, 0,
                                      (hostId * hostNy + i * devNy) * gridNx * equilNz * 9, d_dPPhi_dP[i],
                                      h_dPPhi_dP[0][0]);

            /*--------------------------------------------MHD---------------------------------------------*/

            H2DAllocator.hostToDevice(
                (devNy + 2 * gridGhost) * gridNxz, 0, (hostId * hostNy + i * devNy) * gridNxz, d_Phi_midl[i],
                h_Phi[0][0], d_Phi_midr[i], h_Phi[0][0], d_dJpB_midl[i], h_dJpB[0][0], d_dJpB_midr[i], h_dJpB[0][0],
                d_dPe_midl[i], h_dPe[0][0], d_dPe_midr[i], h_dPe[0][0], d_dPi_midl[i], h_globalPi[0][0], d_dPi_midr[i],
                h_globalPi[0][0], d_dPa_midl[i], h_globalPa[0][0], d_dPa_midr[i], h_globalPa[0][0], d_dPb_midl[i],
                h_globalPb[0][0], d_dPb_midr[i], h_globalPb[0][0], d_dNi_midl[i], h_globalNi[0][0], d_dNi_midr[i],
                h_globalNi[0][0], d_dNa_midl[i], h_globalNa[0][0], d_dNa_midr[i], h_globalNa[0][0], d_dNb_midl[i],
                h_globalNb[0][0], d_dNb_midr[i], h_globalNb[0][0], d_Apt_midl[i], h_dPe[0][0], d_Apt_midr[i],
                h_dPe[0][0], d_w_beg[i], h_dPe[0][0], d_w_midl[i], h_dPe[0][0], d_w_midr[i], h_dPe[0][0], d_w_end[i],
                h_dPe[0][0], d_A_beg[i], h_A[0][0], d_A_midl[i], h_A[0][0], d_A_midr[i], h_dPe[0][0], d_A_end[i],
                h_dPe[0][0], d_dNe_beg[i], h_dNe[0][0], d_dNe_midl[i], h_dNe[0][0], d_dNe_midr[i], h_dPe[0][0],
                d_dNe_end[i], h_dPe[0][0], d_dTe_beg[i], h_dTe[0][0], d_dTe_midl[i], h_dTe[0][0], d_dTe_midr[i],
                h_dPe[0][0], d_dTe_end[i], h_dPe[0][0], d_dP_beg[i], h_dP[0][0], d_dP_midl[i], h_dP[0][0], d_dP_midr[i],
                h_dPe[0][0], d_dP_end[i], h_dPe[0][0]);

            /*--------------------------------------------PIC---------------------------------------------*/

            if (ifIon) {

                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Ion_keys_in[i], h_Ion_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Ion_keys_out[i], h_Ion_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Ion_values_in[i],
                                          h_Ion_values[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Ion_values_out[i],
                                          h_Ion_values[0]);
            }

            if (ifAlpha) {

                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Alpha_keys_in[i], h_Alpha_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Alpha_keys_out[i], h_Alpha_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Alpha_values_in[i],
                                          h_Alpha_values[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Alpha_values_out[i],
                                          h_Alpha_values[0]);
            }

            if (ifBeam) {

                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Beam_keys_in[i], h_Beam_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev, 0, (size_t)i * picDev, d_Beam_keys_out[i], h_Beam_keys[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Beam_values_in[i],
                                          h_Beam_values[0]);
                H2DAllocator.hostToDevice((size_t)picDev * 7, 0, (size_t)i * picDev * 7, d_Beam_values_out[i],
                                          h_Beam_values[0]);
            }

            H2DAllocator.hostToDevice(cellNx * qStride, 0, 0, d_pic1d[i], h_pic1d[0]);
            if (NFP == 1)
                H2DAllocator.hostToDevice(cellNy * cellNx * tileStride2D, 0, 0, d_pic2d[i], h_pic2d[0]);
            else
                H2DAllocator.hostToDevice(cellNy * cellNxz * tileStride3D, 0, 0, d_pic2d[i], h_pic2d[0]);
            H2DAllocator.hostToDevice(gridNyPlusGhost * gridNx * gridNzPlusGhost * 8, 0, 0, d_pic3d[i], h_pic3d[0]);

            H2DAllocator.hostToDevice(gridNyPlusGhost * gridNxz, 0, 0, d_globalPi[i], h_dPe[0][0], d_globalPa[i],
                                      h_dPe[0][0], d_globalPb[i], h_dPe[0][0], d_globalNi[i], h_dPe[0][0],
                                      d_globalNa[i], h_dPe[0][0], d_globalNb[i], h_dPe[0][0]);

            H2DAllocator.hostToDevice(gridNyPlusGhost * gridNxz, 0, 0, d_globalA[i], h_dPe[0][0], d_globalPhi[i],
                                      h_dPe[0][0], d_globalApt[i], h_dPe[0][0]);
        }

        if (hostId == 0) {
            size_t avail, total, used;
            CUDACHECK(cudaSetDevice(localId * devNums));
            CUDACHECK(cudaMemGetInfo(&avail, &total));
            used = total - avail;
            std::cout << BOLDYELLOW << "Device memory used: " << (double)used / 1024 / 1024 / 1024 << " GB." << RESET
                      << std::endl;
            logDone();
        }

        /*-----------------------------------CUB Radix Sort Storage-----------------------------------*/

        if (ifIon || ifAlpha || ifBeam) {

            logStart("Allocate memory on device for sorting particles.");

            auto setupRadixSort = [&](bool enable, void** storage, std::vector<size_t>& storageBytes, int** keys_in,
                                      int** keys_out, int** sort_ids_in, int** sort_ids_out, picReal** values_in,
                                      picReal** values_out) {
                if (!enable)
                    return;
                for (int i = 0; i < devNums; i++) {
                    CUDACHECK(cudaSetDevice(localId * devNums + i));
                    cub::DeviceRadixSort::SortPairs(storage[i], storageBytes[i], keys_in[i], keys_out[i],
                                                    sort_ids_in[i], sort_ids_out[i], picDev);
                    CUDACHECK(cudaMalloc(&storage[i], storageBytes[i]));
                    PICInitSortIds<<<SortGridDimx, SortBlockDimx, 0, 0>>>(sort_ids_in[i]);
                    if (!toBool<ifContinue> || continueSteps == 0) {
                        cub::DeviceRadixSort::SortPairs(storage[i], storageBytes[i], keys_in[i], keys_out[i],
                                                        sort_ids_in[i], sort_ids_out[i], picDev);
                        PICReorderValues<<<SortGridDimx, SortBlockDimx, 0, 0>>>(sort_ids_out[i], values_in[i],
                                                                                values_out[i]);

                        int* temp_keys = keys_in[i];
                        keys_in[i] = keys_out[i];
                        keys_out[i] = temp_keys;

                        picReal* temp_values = values_in[i];
                        values_in[i] = values_out[i];
                        values_out[i] = temp_values;
                    }
                }
            };
            setupRadixSort(ifIon, d_Ion_storage, d_Ion_storage_bytes, d_Ion_keys_in, d_Ion_keys_out, d_Ion_sort_ids_in,
                           d_Ion_sort_ids_out, d_Ion_values_in, d_Ion_values_out);
            setupRadixSort(ifAlpha, d_Alpha_storage, d_Alpha_storage_bytes, d_Alpha_keys_in, d_Alpha_keys_out,
                           d_Alpha_sort_ids_in, d_Alpha_sort_ids_out, d_Alpha_values_in, d_Alpha_values_out);
            setupRadixSort(ifBeam, d_Beam_storage, d_Beam_storage_bytes, d_Beam_keys_in, d_Beam_keys_out,
                           d_Beam_sort_ids_in, d_Beam_sort_ids_out, d_Beam_values_in, d_Beam_values_out);

            if (hostId == 0) {
                size_t avail, total, used;
                CUDACHECK(cudaSetDevice(localId * devNums));
                CUDACHECK(cudaMemGetInfo(&avail, &total));
                used = total - avail;
                std::cout << BOLDYELLOW << "Device memory used: " << (double)used / 1024 / 1024 / 1024 << " GB."
                          << RESET << std::endl;
                logDone();
            }
        }
    }
    void memcpyDeviceToHost(const std::string& finalDir) {

        if (hostId == 0)
            std::cout << BOLDYELLOW << "Start: Output results of this simulation." << RESET << std::endl;

        const MPI_Datatype mpiMhdType = std::is_same_v<mhdReal, double> ? MPI_DOUBLE : MPI_FLOAT;
        const size_t hostSlabLen = (size_t)hostNy * gridNxz;
        const size_t devSlabLen = (size_t)devNy * gridNxz;

        /*------------------------------Density / Diffusivity (6 fields)------------------------------*/

        auto reduceField = [&](std::vector<mhdReal>& hostBuf, mhdReal** devBuf) {
            const size_t fieldLen = hostBuf.size();
            std::vector<mhdReal> localSum(fieldLen, 0);
            std::vector<mhdReal> perDev(fieldLen);
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaMemcpy(perDev.data(), devBuf[i], sizeof(mhdReal) * fieldLen, cudaMemcpyDeviceToHost));
                for (size_t k = 0; k < fieldLen; k++)
                    localSum[k] += perDev[k];
            }
            MPICHECK(MPI_Reduce(localSum.data(), hostBuf.data(), fieldLen, mpiMhdType, MPI_SUM, 0, MPI_COMM_WORLD));
        };

        if constexpr (std::is_same_v<::ifDiagDensity, trueType>) {
            if (ifIon)
                reduceField(h_IonDensity, d_IonDensity);
            if (ifAlpha)
                reduceField(h_AlphaDensity, d_AlphaDensity);
            if (ifBeam)
                reduceField(h_BeamDensity, d_BeamDensity);
        }

        if constexpr (std::is_same_v<::ifDiagDiffusivity, trueType>) {
            if (ifIon)
                reduceField(h_IonDiffusivity, d_IonDiffusivity);
            if (ifAlpha)
                reduceField(h_AlphaDiffusivity, d_AlphaDiffusivity);
            if (ifBeam)
                reduceField(h_BeamDiffusivity, d_BeamDiffusivity);
        }

        if constexpr (std::is_same_v<ifOutputPhaseSpaceDeltaF, trueType>) {
            if (ifIon)
                reduceField(h_IonPhaseDeltaF, d_IonPhaseDeltaF);
            if (ifAlpha)
                reduceField(h_AlphaPhaseDeltaF, d_AlphaPhaseDeltaF);
            if (ifBeam)
                reduceField(h_BeamPhaseDeltaF, d_BeamPhaseDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPhaseSpacePower, trueType>) {
            if (ifIon)
                reduceField(h_IonPhasePower, d_IonPhasePower);
            if (ifAlpha)
                reduceField(h_AlphaPhasePower, d_AlphaPhasePower);
            if (ifBeam)
                reduceField(h_BeamPhasePower, d_BeamPhasePower);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpaceDeltaF, trueType>) {
            if (ifIon)
                reduceField(h_IonPitchDeltaF, d_IonPitchDeltaF);
            if (ifAlpha)
                reduceField(h_AlphaPitchDeltaF, d_AlphaPitchDeltaF);
            if (ifBeam)
                reduceField(h_BeamPitchDeltaF, d_BeamPitchDeltaF);
        }

        if constexpr (std::is_same_v<ifOutputPitchSpacePower, trueType>) {
            if (ifIon)
                reduceField(h_IonPitchPower, d_IonPitchPower);
            if (ifAlpha)
                reduceField(h_AlphaPitchPower, d_AlphaPitchPower);
            if (ifBeam)
                reduceField(h_BeamPitchPower, d_BeamPitchPower);
        }

        /*--------------------------------MHD Perturbation (14 fields)--------------------------------*/

        auto gatherField = [&](mhdReal* hostBase, mhdReal** midlSrc) {
            std::vector<mhdReal> localSlab(hostSlabLen);
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaMemcpy(localSlab.data() + i * devSlabLen, midlSrc[i] + gridGhost * gridNxz,
                                     sizeof(mhdReal) * devSlabLen, cudaMemcpyDeviceToHost));
            }
            MPICHECK(MPI_Gather(localSlab.data(), hostSlabLen, mpiMhdType, hostBase + gridGhost * gridNxz, hostSlabLen,
                                mpiMhdType, 0, MPI_COMM_WORLD));
        };

        gatherField(h_w[0][0], d_w_midl);
        gatherField(h_A[0][0], d_A_midl);
        gatherField(h_dNe[0][0], d_dNe_midl);
        gatherField(h_dTe[0][0], d_dTe_midl);
        gatherField(h_dP[0][0], d_dP_midl);
        gatherField(h_Phi[0][0], d_Phi_midl);
        gatherField(h_dJpB[0][0], d_dJpB_midl);
        gatherField(h_dPe[0][0], d_dPe_midl);
        gatherField(h_globalPi[0][0], d_dPi_midl);
        gatherField(h_globalPa[0][0], d_dPa_midl);
        gatherField(h_globalPb[0][0], d_dPb_midl);
        gatherField(h_globalNi[0][0], d_dNi_midl);
        gatherField(h_globalNa[0][0], d_dNa_midl);
        gatherField(h_globalNb[0][0], d_dNb_midl);

        /*-------------------------------Output Totals (8 conditional)--------------------------------*/

        CUDACHECK(cudaSetDevice(localId * devNums));
        if (ifOutputPhi)
            CUDACHECK(cudaMemcpy(h_totalPhi.data(), d_totalPhi[0], sizeof(mhdReal) * h_totalPhi.size(),
                                 cudaMemcpyDeviceToHost));
        if (ifOutputA)
            CUDACHECK(
                cudaMemcpy(h_totalA.data(), d_totalA[0], sizeof(mhdReal) * h_totalA.size(), cudaMemcpyDeviceToHost));
        if (ifOutputdNe)
            CUDACHECK(cudaMemcpy(h_totaldNe.data(), d_totaldNe[0], sizeof(mhdReal) * h_totaldNe.size(),
                                 cudaMemcpyDeviceToHost));
        if (ifOutputdTe)
            CUDACHECK(cudaMemcpy(h_totaldTe.data(), d_totaldTe[0], sizeof(mhdReal) * h_totaldTe.size(),
                                 cudaMemcpyDeviceToHost));
        if (ifOutputdP)
            CUDACHECK(
                cudaMemcpy(h_totaldP.data(), d_totaldP[0], sizeof(mhdReal) * h_totaldP.size(), cudaMemcpyDeviceToHost));
        if (ifOutputdPi)
            CUDACHECK(cudaMemcpy(h_totaldPi.data(), d_totaldPi[0], sizeof(mhdReal) * h_totaldPi.size(),
                                 cudaMemcpyDeviceToHost));
        if (ifOutputdPa)
            CUDACHECK(cudaMemcpy(h_totaldPa.data(), d_totaldPa[0], sizeof(mhdReal) * h_totaldPa.size(),
                                 cudaMemcpyDeviceToHost));
        if (ifOutputdPb)
            CUDACHECK(cudaMemcpy(h_totaldPb.data(), d_totaldPb[0], sizeof(mhdReal) * h_totaldPb.size(),
                                 cudaMemcpyDeviceToHost));

        /*-------------------Amplitude / Frequency / Mode / Epara (sampling device)-------------------*/

        int localDevIdx;
        if (hostNums == 1)
            localDevIdx = (devNums == 1) ? 0 : devNums / 2;
        else
            localDevIdx = 0;
        CUDACHECK(cudaSetDevice(localId * devNums + localDevIdx));
        if constexpr (std::is_same_v<::ifDiagAmplitude, trueType>) {
            CUDACHECK(cudaMemcpy(h_amplitude.data(), d_amplitude[localDevIdx], sizeof(mhdReal) * h_amplitude.size(),
                                 cudaMemcpyDeviceToHost));
            CUDACHECK(cudaMemcpy(h_modeReal.data(), d_modeReal[localDevIdx], sizeof(mhdReal) * h_modeReal.size(),
                                 cudaMemcpyDeviceToHost));
            CUDACHECK(cudaMemcpy(h_modeImag.data(), d_modeImag[localDevIdx], sizeof(mhdReal) * h_modeImag.size(),
                                 cudaMemcpyDeviceToHost));
        }
        if constexpr (std::is_same_v<::ifDiagFrequency, trueType>)
            CUDACHECK(cudaMemcpy(h_frequency.data(), d_frequency[localDevIdx], sizeof(mhdReal) * h_frequency.size(),
                                 cudaMemcpyDeviceToHost));
        if constexpr (std::is_same_v<::ifDiagShearing, trueType>)
            CUDACHECK(cudaMemcpy(h_shearing.data(), d_shearing[localDevIdx], sizeof(mhdReal) * h_shearing.size(),
                                 cudaMemcpyDeviceToHost));
        if constexpr (std::is_same_v<::ifDiagEparallel, trueType>) {
            CUDACHECK(cudaMemcpy(h_Epara.data(), d_Epara[localDevIdx], sizeof(mhdReal) * h_Epara.size(),
                                 cudaMemcpyDeviceToHost));
            CUDACHECK(cudaMemcpy(h_EparaES.data(), d_EparaES[localDevIdx], sizeof(mhdReal) * h_EparaES.size(),
                                 cudaMemcpyDeviceToHost));
        }
        if constexpr (std::is_same_v<::ifDiagZFDrive, trueType>) {
            CUDACHECK(cudaMemcpy(h_MaxwellDrive.data(), d_MaxwellDrive[localDevIdx],
                                 sizeof(mhdReal) * h_MaxwellDrive.size(), cudaMemcpyDeviceToHost));
            CUDACHECK(cudaMemcpy(h_ReynoldsDrive.data(), d_ReynoldsDrive[localDevIdx],
                                 sizeof(mhdReal) * h_ReynoldsDrive.size(), cudaMemcpyDeviceToHost));
            CUDACHECK(cudaMemcpy(h_dwdtTotal.data(), d_dwdtTotal[localDevIdx], sizeof(mhdReal) * h_dwdtTotal.size(),
                                 cudaMemcpyDeviceToHost));
        }

        /*------------------------------PIC Keys / Values (per species)-------------------------------*/

        if (ifIon) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaMemcpy(h_Ion_keys[i], d_Ion_keys_in[i], sizeof(int) * picDev, cudaMemcpyDeviceToHost));
                CUDACHECK(cudaMemcpy(h_Ion_values[i], d_Ion_values_in[i], sizeof(picReal) * picDev * 7,
                                     cudaMemcpyDeviceToHost));
            }
        }
        if (ifAlpha) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(
                    cudaMemcpy(h_Alpha_keys[i], d_Alpha_keys_in[i], sizeof(int) * picDev, cudaMemcpyDeviceToHost));
                CUDACHECK(cudaMemcpy(h_Alpha_values[i], d_Alpha_values_in[i], sizeof(picReal) * picDev * 7,
                                     cudaMemcpyDeviceToHost));
            }
        }
        if (ifBeam) {
            for (int i = 0; i < devNums; i++) {
                CUDACHECK(cudaSetDevice(localId * devNums + i));
                CUDACHECK(cudaMemcpy(h_Beam_keys[i], d_Beam_keys_in[i], sizeof(int) * picDev, cudaMemcpyDeviceToHost));
                CUDACHECK(cudaMemcpy(h_Beam_values[i], d_Beam_values_in[i], sizeof(picReal) * picDev * 7,
                                     cudaMemcpyDeviceToHost));
            }
        }

        /*-----------------------------------PIC Continuation File------------------------------------*/

        const size_t keysBytes = sizeof(int) * (size_t)devNums * picDev;
        const size_t valuesBytes = sizeof(picReal) * (size_t)devNums * picDev * 7;
        const size_t speciesSize = sizeof(picReal) + keysBytes + valuesBytes;
        const int enabledCount = (ifIon ? 1 : 0) + (ifAlpha ? 1 : 0) + (ifBeam ? 1 : 0);
        const size_t rankSize = enabledCount * speciesSize;
        const size_t fileSize = (size_t)hostNums * rankSize;

        auto writeBytes = [&](MPI_File fileHandle, size_t offset, const void* data, size_t bytes) {
            constexpr size_t chunkBytes = 1ULL << 30;
            const char* ptr = reinterpret_cast<const char*>(data);

            for (size_t done = 0; done < bytes;) {
                const size_t chunk = (bytes - done > chunkBytes) ? chunkBytes : bytes - done;
                MPICHECK(MPI_File_write_at_all(fileHandle, (MPI_Offset)(offset + done), const_cast<char*>(ptr + done),
                                               (int)chunk, MPI_BYTE, MPI_STATUS_IGNORE));
                done += chunk;
            }
        };

        auto writeFinalPicData = [&](picReal* picConst, int** picKeys, picReal** picValues, size_t intraRankOffset) {
            const std::string filename =
                finalDir + "/PICContinue_" + std::to_string(continueSteps + totalSteps) + ".bin";
            const size_t offset = (size_t)hostId * rankSize + intraRankOffset;

            MPI_File fileHandle;
            MPICHECK(MPI_File_open(MPI_COMM_WORLD, filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL,
                                   &fileHandle));
            MPICHECK(MPI_File_set_size(fileHandle, (MPI_Offset)fileSize));

            writeBytes(fileHandle, offset, picConst, sizeof(picReal));
            writeBytes(fileHandle, offset + sizeof(picReal), picKeys[0], keysBytes);
            writeBytes(fileHandle, offset + sizeof(picReal) + keysBytes, picValues[0], valuesBytes);

            MPICHECK(MPI_File_close(&fileHandle));
        };

        size_t off = 0;
        if (ifIon) {
            writeFinalPicData(&IonConst, h_Ion_keys, h_Ion_values, off);
            off += speciesSize;
        }
        if (ifAlpha) {
            writeFinalPicData(&AlphaConst, h_Alpha_keys, h_Alpha_values, off);
            off += speciesSize;
        }
        if (ifBeam)
            writeFinalPicData(&BeamConst, h_Beam_keys, h_Beam_values, off);

        /*--------------------------------------Bin File Output---------------------------------------*/

        auto writeBin = [&](const std::string& path, const void* data, size_t bytes) {
            std::ofstream o(path, std::ios::out | std::ios::binary);
            o.write((const char*)data, bytes);
        };

        if (hostId == hostNums / 2) {
            if (ifDiagAmplitude) {
                writeBin(finalDir + "/amplitude.bin", h_amplitude.data(), sizeof(mhdReal) * h_amplitude.size());
                writeBin(finalDir + "/RealMode.bin", h_modeReal.data(), sizeof(mhdReal) * h_modeReal.size());
                writeBin(finalDir + "/ImagMode.bin", h_modeImag.data(), sizeof(mhdReal) * h_modeImag.size());
            }
            if (ifDiagFrequency)
                writeBin(finalDir + "/frequency.bin", h_frequency.data(), sizeof(mhdReal) * h_frequency.size());
            if (ifDiagShearing)
                writeBin(finalDir + "/shearing.bin", h_shearing.data(), sizeof(mhdReal) * h_shearing.size());
            if (ifDiagEparallel) {
                writeBin(finalDir + "/Epara.bin", h_Epara.data(), sizeof(mhdReal) * h_Epara.size());
                writeBin(finalDir + "/EparaES.bin", h_EparaES.data(), sizeof(mhdReal) * h_EparaES.size());
            }
            if (ifDiagZFDrive) {
                writeBin(finalDir + "/MaxwellDrive.bin", h_MaxwellDrive.data(),
                         sizeof(mhdReal) * h_MaxwellDrive.size());
                writeBin(finalDir + "/ReynoldsDrive.bin", h_ReynoldsDrive.data(),
                         sizeof(mhdReal) * h_ReynoldsDrive.size());
                writeBin(finalDir + "/ZonalDrive.bin", h_dwdtTotal.data(), sizeof(mhdReal) * h_dwdtTotal.size());
            }
        }

        if (hostId == 0) {
            if (ifDiagDensity) {
                if (ifIon)
                    writeBin(finalDir + "/IonDensity.bin", h_IonDensity.data(), sizeof(mhdReal) * h_IonDensity.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaDensity.bin", h_AlphaDensity.data(),
                             sizeof(mhdReal) * h_AlphaDensity.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamDensity.bin", h_BeamDensity.data(),
                             sizeof(mhdReal) * h_BeamDensity.size());
            }
            if (ifDiagDiffusivity) {
                if (ifIon)
                    writeBin(finalDir + "/IonDiffusivity.bin", h_IonDiffusivity.data(),
                             sizeof(mhdReal) * h_IonDiffusivity.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaDiffusivity.bin", h_AlphaDiffusivity.data(),
                             sizeof(mhdReal) * h_AlphaDiffusivity.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamDiffusivity.bin", h_BeamDiffusivity.data(),
                             sizeof(mhdReal) * h_BeamDiffusivity.size());
            }

            if (ifOutputPhi)
                writeBin(finalDir + "/totalPhi.bin", h_totalPhi.data(), sizeof(mhdReal) * h_totalPhi.size());
            if (ifOutputA)
                writeBin(finalDir + "/totalA.bin", h_totalA.data(), sizeof(mhdReal) * h_totalA.size());
            if (ifOutputdNe)
                writeBin(finalDir + "/totaldNe.bin", h_totaldNe.data(), sizeof(mhdReal) * h_totaldNe.size());
            if (ifOutputdTe)
                writeBin(finalDir + "/totaldTe.bin", h_totaldTe.data(), sizeof(mhdReal) * h_totaldTe.size());
            if (ifOutputdP)
                writeBin(finalDir + "/totaldP.bin", h_totaldP.data(), sizeof(mhdReal) * h_totaldP.size());
            if (ifOutputdPi)
                writeBin(finalDir + "/totaldPi.bin", h_totaldPi.data(), sizeof(mhdReal) * h_totaldPi.size());
            if (ifOutputdPa)
                writeBin(finalDir + "/totaldPa.bin", h_totaldPa.data(), sizeof(mhdReal) * h_totaldPa.size());
            if (ifOutputdPb)
                writeBin(finalDir + "/totaldPb.bin", h_totaldPb.data(), sizeof(mhdReal) * h_totaldPb.size());

            if constexpr (std::is_same_v<ifOutputPhaseSpaceDeltaF, trueType>) {

                const size_t snapShots = (size_t)(totalSteps / outputSteps + 1);

                auto updateBoundary = [&](std::vector<mhdReal>& buf) {
                    for (size_t s = 0; s < snapShots; s++) {
                        mhdReal* slice = buf.data() + s * (size_t)gridE * gridPphi * gridLambda;
                        for (int ie = 0; ie < gridE; ie++) {
                            for (int ip = 0; ip < gridPphi; ip++) {
                                for (int il = 0; il < gridLambda; il++) {
                                    int onE = (ie == 0 || ie == gridE - 1);
                                    int onP = (ip == 0 || ip == gridPphi - 1);
                                    int onL = (il == 0 || il == gridLambda - 1);
                                    int hits = onE + onP + onL;
                                    if (hits == 0)
                                        continue;
                                    mhdReal scale = (hits == 3) ? 8 : (hits == 2) ? 4 : 2;
                                    slice[(ie * gridPphi + ip) * gridLambda + il] *= scale;
                                }
                            }
                        }
                    }
                };

                if (ifIon)
                    updateBoundary(h_IonPhaseDeltaF);
                if (ifAlpha)
                    updateBoundary(h_AlphaPhaseDeltaF);
                if (ifBeam)
                    updateBoundary(h_BeamPhaseDeltaF);

                if (ifIon)
                    writeBin(finalDir + "/IonPhaseDeltaF.bin", h_IonPhaseDeltaF.data(),
                             sizeof(mhdReal) * h_IonPhaseDeltaF.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaPhaseDeltaF.bin", h_AlphaPhaseDeltaF.data(),
                             sizeof(mhdReal) * h_AlphaPhaseDeltaF.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamPhaseDeltaF.bin", h_BeamPhaseDeltaF.data(),
                             sizeof(mhdReal) * h_BeamPhaseDeltaF.size());
            }

            if constexpr (std::is_same_v<ifOutputPhaseSpacePower, trueType>) {

                auto updateBoundary = [&](std::vector<mhdReal>& buf) {
                    for (int snapShot = 0; snapShot < totalSteps / outputSteps + 1; snapShot++) {
                        for (int mode = leftN; mode <= rightN; mode++) {
                            int modeIdx = mode - leftN;
                            mhdReal* slice = buf.data() + ((size_t)snapShot * (rightN - leftN + 1) + modeIdx) * gridE *
                                                              gridPphi * gridLambda;
                            for (int ie = 0; ie < gridE; ie++) {
                                for (int ip = 0; ip < gridPphi; ip++) {
                                    for (int il = 0; il < gridLambda; il++) {
                                        int onE = (ie == 0 || ie == gridE - 1);
                                        int onP = (ip == 0 || ip == gridPphi - 1);
                                        int onL = (il == 0 || il == gridLambda - 1);
                                        int hits = onE + onP + onL;
                                        if (hits == 0)
                                            continue;
                                        mhdReal scale = (hits == 3) ? 8 : (hits == 2) ? 4 : 2;
                                        slice[(ie * gridPphi + ip) * gridLambda + il] *= scale;
                                    }
                                }
                            }
                        }
                    }
                };

                if (ifIon)
                    updateBoundary(h_IonPhasePower);
                if (ifAlpha)
                    updateBoundary(h_AlphaPhasePower);
                if (ifBeam)
                    updateBoundary(h_BeamPhasePower);

                if (ifIon)
                    writeBin(finalDir + "/IonPhasePower.bin", h_IonPhasePower.data(),
                             sizeof(mhdReal) * h_IonPhasePower.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaPhasePower.bin", h_AlphaPhasePower.data(),
                             sizeof(mhdReal) * h_AlphaPhasePower.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamPhasePower.bin", h_BeamPhasePower.data(),
                             sizeof(mhdReal) * h_BeamPhasePower.size());
            }

            if constexpr (std::is_same_v<ifOutputPitchSpaceDeltaF, trueType>) {

                const size_t snapShots = (size_t)(totalSteps / outputSteps + 1);

                auto updateBoundary = [&](std::vector<mhdReal>& buf) {
                    for (size_t s = 0; s < snapShots; s++) {
                        mhdReal* slice = buf.data() + s * (size_t)gridVpara * gridVperp;
                        for (int iv = 0; iv < gridVpara; iv++) {
                            for (int ip = 0; ip < gridVperp; ip++) {
                                int onV = (iv == 0 || iv == gridVpara - 1);
                                int onP = (ip == 0 || ip == gridVperp - 1);
                                int hits = onV + onP;
                                if (hits == 0)
                                    continue;
                                mhdReal scale = (hits == 2) ? 4 : 2;
                                slice[iv * gridVperp + ip] *= scale;
                            }
                        }
                    }
                };

                if (ifIon)
                    updateBoundary(h_IonPitchDeltaF);
                if (ifAlpha)
                    updateBoundary(h_AlphaPitchDeltaF);
                if (ifBeam)
                    updateBoundary(h_BeamPitchDeltaF);

                if (ifIon)
                    writeBin(finalDir + "/IonPitchDeltaF.bin", h_IonPitchDeltaF.data(),
                             sizeof(mhdReal) * h_IonPitchDeltaF.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaPitchDeltaF.bin", h_AlphaPitchDeltaF.data(),
                             sizeof(mhdReal) * h_AlphaPitchDeltaF.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamPitchDeltaF.bin", h_BeamPitchDeltaF.data(),
                             sizeof(mhdReal) * h_BeamPitchDeltaF.size());
            }

            if constexpr (std::is_same_v<ifOutputPitchSpacePower, trueType>) {

                auto updateBoundary = [&](std::vector<mhdReal>& buf) {
                    for (int snapShot = 0; snapShot < totalSteps / outputSteps + 1; snapShot++) {
                        for (int mode = leftN; mode <= rightN; mode++) {
                            int modeIdx = mode - leftN;
                            mhdReal* slice = buf.data() + ((size_t)snapShot * (rightN - leftN + 1) + modeIdx) *
                                                              gridVpara * gridVperp;
                            for (int iv = 0; iv < gridVpara; iv++) {
                                for (int ip = 0; ip < gridVperp; ip++) {
                                    int onV = (iv == 0 || iv == gridVpara - 1);
                                    int onP = (ip == 0 || ip == gridVperp - 1);
                                    int hits = onV + onP;
                                    if (hits == 0)
                                        continue;
                                    mhdReal scale = (hits == 2) ? 4 : 2;
                                    slice[iv * gridVperp + ip] *= scale;
                                }
                            }
                        }
                    }
                };

                if (ifIon)
                    updateBoundary(h_IonPitchPower);
                if (ifAlpha)
                    updateBoundary(h_AlphaPitchPower);
                if (ifBeam)
                    updateBoundary(h_BeamPitchPower);

                if (ifIon)
                    writeBin(finalDir + "/IonPitchPower.bin", h_IonPitchPower.data(),
                             sizeof(mhdReal) * h_IonPitchPower.size());
                if (ifAlpha)
                    writeBin(finalDir + "/AlphaPitchPower.bin", h_AlphaPitchPower.data(),
                             sizeof(mhdReal) * h_AlphaPitchPower.size());
                if (ifBeam)
                    writeBin(finalDir + "/BeamPitchPower.bin", h_BeamPitchPower.data(),
                             sizeof(mhdReal) * h_BeamPitchPower.size());
            }

            writeBin(finalDir + "/w.bin", h_w[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/A.bin", h_A[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dNe.bin", h_dNe[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dTe.bin", h_dTe[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dP.bin", h_dP[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/Phi.bin", h_Phi[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dJpB.bin", h_dJpB[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dPe.bin", h_dPe[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dPi.bin", h_globalPi[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dPa.bin", h_globalPa[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dPb.bin", h_globalPb[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dNi.bin", h_globalNi[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dNa.bin", h_globalNa[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);
            writeBin(finalDir + "/dNb.bin", h_globalNb[0][0] + gridGhost * gridNxz, sizeof(mhdReal) * gridNy * gridNxz);

            std::vector<mhdReal> MHDFinalPerturbation(gridNy * gridNxz * 11);

            for (int j = 0; j < gridNy; j++) {
                for (int i = 0; i < gridNx; i++) {
                    for (int k = 0; k < gridNz; k++) {
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 0 * gridNy * gridNxz] =
                            h_Phi[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 1 * gridNy * gridNxz] =
                            h_A[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 2 * gridNy * gridNxz] =
                            h_dNe[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 3 * gridNy * gridNxz] =
                            h_dTe[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 4 * gridNy * gridNxz] =
                            h_dP[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 5 * gridNy * gridNxz] =
                            h_globalPi[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 6 * gridNy * gridNxz] =
                            h_globalPa[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 7 * gridNy * gridNxz] =
                            h_globalPb[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 8 * gridNy * gridNxz] =
                            h_globalNi[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 9 * gridNy * gridNxz] =
                            h_globalNa[j + gridGhost][i][k];
                        MHDFinalPerturbation[j * gridNxz + i * gridNz + k + 10 * gridNy * gridNxz] =
                            h_globalNb[j + gridGhost][i][k];
                    }
                }
            }

            writeBin(finalDir + "/MHDContinue_" + std::to_string(continueSteps + totalSteps) + ".bin",
                     MHDFinalPerturbation.data(), sizeof(mhdReal) * MHDFinalPerturbation.size());
        }

        if (hostId == 0) {
            std::cout << BOLDGREEN << "Done." << RESET << std::endl;
            std::cout << std::endl;
        }
    }

    void loadMHDEquilibrium(std::string file) {

        logStart("Load MHD equilibrium.");

        std::ifstream input;
        size_t bytes;
        size_t length;

        input.open(file, std::ios::in | std::ios::binary);
        input.seekg(0, std::ios::end);
        bytes = input.tellg();
        length = bytes / sizeof(double);
        std::vector<double> binaryData(length);
        input.seekg(0, std::ios::beg);
        input.read(reinterpret_cast<char*>(&binaryData[0]), bytes);
        input.close();

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNyPlusGhost; j++)
                h_qtheta[j][i] = binaryData[i * gridNyPlusGhost * equilNz + j * equilNz + 0];
        }

        Allocator B2HAllocator;

        B2HAllocator.binaryToHost(
            gridNx * gridNyPlusGhost * equilNz, gridNx, gridNyPlusGhost, equilNz, binaryData, SFAconxx, SFAconxx_px,
            SFAconxx_py, SFAconxx_pz, SFAconxy, SFAconxy_px, SFAconxy_py, SFAconxy_pz, SFAconyy, SFAconyy_px,
            SFAconyy_py, SFAconyy_pz, SFAconxz, SFAconxz_px, SFAconxz_py, SFAconxz_pz, SFAconyz, SFAconyz_px,
            SFAconyz_py, SFAconyz_pz, SFAconzz, SFAconzz_px, SFAconzz_py, SFAconzz_pz, SFAcovxx, SFAcovxx_px,
            SFAcovxx_py, SFAcovxx_pz, SFAcovxy, SFAcovxy_px, SFAcovxy_py, SFAcovxy_pz, SFAcovyy, SFAcovyy_px,
            SFAcovyy_py, SFAcovyy_pz, SFAcovxz, SFAcovxz_px, SFAcovxz_py, SFAcovxz_pz, SFAcovyz, SFAcovyz_px,
            SFAcovyz_py, SFAcovyz_pz, SFAcovzz, SFAcovzz_px, SFAcovzz_py, SFAcovzz_pz);

        B2HAllocator.binaryToHost(
            gridNx * gridNyPlusGhost * equilNz * 49, gridNx, gridNy, equilNz, binaryData, q, q_px, psip, psip_px, Ni,
            Ni_px, Ti, Ti_px, Pi, Pi_px, Ne, Ne_px, Te, Te_px, Pe, Pe_px, Na, Na_px, Ta, Ta_px, Nb, Nb_px, Tb, Tb_px,
            gconxx, gconxx_px, gconxx_py, gconxx_pz, gconxy, gconxy_px, gconxy_py, gconxy_pz, gconyy, gconyy_px,
            gconyy_py, gconyy_pz, gconxz, gconxz_px, gconxz_py, gconxz_pz, gconyz, gconyz_px, gconyz_py, gconyz_pz,
            gconzz, gconzz_px, gconzz_py, gconzz_pz, gcovxx, gcovxx_px, gcovxx_py, gcovxx_pz, gcovxy, gcovxy_px,
            gcovxy_py, gcovxy_pz, gcovyy, gcovyy_px, gcovyy_py, gcovyy_pz, gcovxz, gcovxz_px, gcovxz_py, gcovxz_pz,
            gcovyz, gcovyz_px, gcovyz_py, gcovyz_pz, gcovzz, gcovzz_px, gcovzz_py, gcovzz_pz, J, J_px, J_py, J_pz, Bny,
            Bny_px, Bny_py, Bny_pz, JpB, JpB_px, JpB_py, JpB_pz, Rho, Rho_px, Rho_py, Rho_pz, Va, Va_px, Va_py, Va_pz,
            R, R_px, R_py, R_pz, Z, Z_px, Z_py, Z_pz, B, B_px, B_py, B_pz, B_px2, B_pxy, B_pxz, B_py2, B_pyz, B_pz2);

        auto loadPICProfile = [&](int index, int offset, double***& field) {
            h_pic1d[index][offset + 0] = field[index][0][0];
            h_pic1d[index][offset + 1] = field[index + 1][0][0];
        };

        auto loadPICStraight = [&](int index, int offset, int i, int j, int k, double***& field) {
            int j0 = (j + 0 - gridGhost + gridNy) % gridNy;
            int j1 = (j + 1 - gridGhost + gridNy) % gridNy;
            if (NFP == 1) {
                h_pic2d[index][offset + 0] = field[i][j0][0];
                h_pic2d[index][offset + 1] = field[i + 1][j0][0];
                h_pic2d[index][offset + 2] = field[i][j1][0];
                h_pic2d[index][offset + 3] = field[i + 1][j1][0];
            } else {
                int k0 = (k + 0 - gridGhost + gridNz) % gridNz;
                int k1 = (k + 1 - gridGhost + gridNz) % gridNz;
                h_pic2d[index][offset + 0] = field[i][j0][k0];
                h_pic2d[index][offset + 1] = field[i + 1][j0][k0];
                h_pic2d[index][offset + 2] = field[i][j1][k0];
                h_pic2d[index][offset + 3] = field[i + 1][j1][k0];
                h_pic2d[index][offset + 4] = field[i][j0][k1];
                h_pic2d[index][offset + 5] = field[i + 1][j0][k1];
                h_pic2d[index][offset + 6] = field[i][j1][k1];
                h_pic2d[index][offset + 7] = field[i + 1][j1][k1];
            }
        };

        auto loadPICAligned = [&](int index, int offset, int i, int j, int k, double***& field) {
            if (NFP == 1) {
                h_pic2d[index][offset + 0] = field[i][j][0];
                h_pic2d[index][offset + 1] = field[i + 1][j][0];
                h_pic2d[index][offset + 2] = field[i][j + 1][0];
                h_pic2d[index][offset + 3] = field[i + 1][j + 1][0];
            } else {
                int k0 = (k + 0 - gridGhost + gridNz) % gridNz;
                int k1 = (k + 1 - gridGhost + gridNz) % gridNz;
                h_pic2d[index][offset + 0] = field[i][j][k0];
                h_pic2d[index][offset + 1] = field[i + 1][j][k0];
                h_pic2d[index][offset + 2] = field[i][j + 1][k0];
                h_pic2d[index][offset + 3] = field[i + 1][j + 1][k0];
                h_pic2d[index][offset + 4] = field[i][j][k1];
                h_pic2d[index][offset + 5] = field[i + 1][j][k1];
                h_pic2d[index][offset + 6] = field[i][j + 1][k1];
                h_pic2d[index][offset + 7] = field[i + 1][j + 1][k1];
            }
        };

        for (int index = 0; index < cellNx; index++) {

            loadPICProfile(index, 0, q);
            loadPICProfile(index, 2, q_px);
            loadPICProfile(index, 4, Na);
            loadPICProfile(index, 6, Na_px);
            loadPICProfile(index, 8, Nb);
            loadPICProfile(index, 10, Nb_px);
            loadPICProfile(index, 12, Ni);
            loadPICProfile(index, 14, Ni_px);
            loadPICProfile(index, 16, Ta);
            loadPICProfile(index, 18, Ta_px);
            loadPICProfile(index, 20, Tb);
            loadPICProfile(index, 22, Tb_px);
            loadPICProfile(index, 24, Ti);
            loadPICProfile(index, 26, Ti_px);
            loadPICProfile(index, 28, psip);

            for (int i = 4; i < 16; i++)
                h_pic1d[index][i] *= 1.0e-19;
        }

        if (NFP == 1) {

            double*** gyroLr;
            double*** gyroLphi;
            double*** gyroAr;
            double*** gyroAphi;

            B2HAllocator.allocateHostArrays(gridNx, gridNy, equilNz, gyroLr, gyroLphi, gyroAr, gyroAphi);

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {
                    for (int k = 0; k < equilNz; k++) {
                        const double grr = R_px[i][j][k] * R_px[i][j][k] + Z_px[i][j][k] * Z_px[i][j][k];
                        const double grt = R_px[i][j][k] * R_py[i][j][k] + Z_px[i][j][k] * Z_py[i][j][k];
                        const double gtt = R_py[i][j][k] * R_py[i][j][k] + Z_py[i][j][k] * Z_py[i][j][k];
                        const double R2 = R[i][j][k] * R[i][j][k];

                        gyroLr[i][j][k] = std::sqrt(grr - grt * grt / gtt);
                        gyroLphi[i][j][k] = std::sqrt(R2 + q[i][0][0] * q[i][0][0] * R2 * R2 / gtt);
                        gyroAr[i][j][k] = grt / gtt;
                        gyroAphi[i][j][k] = q[i][0][0] * R2 / gtt;
                    }
                }
            }

            for (int index = 0; index < cellNy * cellNx; index++) {

                int i = index % cellNx;
                int j = index / cellNx;
                int k = 0;

                loadPICStraight(index, 0, i, j, k, J);
                loadPICStraight(index, 4, i, j, k, B);
                loadPICStraight(index, 8, i, j, k, J_px);
                loadPICStraight(index, 12, i, j, k, J_py);
                loadPICStraight(index, 16, i, j, k, B_px);
                loadPICStraight(index, 20, i, j, k, B_py);

                loadPICAligned(index, 24, i, j, k, SFAcovxy);
                loadPICAligned(index, 28, i, j, k, SFAcovyy);
                loadPICAligned(index, 32, i, j, k, SFAcovyz);
                loadPICAligned(index, 36, i, j, k, SFAcovxy_py);
                loadPICAligned(index, 40, i, j, k, SFAcovyy_px);
                loadPICAligned(index, 44, i, j, k, SFAcovyz_px);
                loadPICAligned(index, 48, i, j, k, SFAcovyz_py);

                loadPICStraight(index, 52, i, j, k, gyroLr);
                loadPICStraight(index, 56, i, j, k, gyroLphi);
                loadPICStraight(index, 60, i, j, k, gyroAr);
                loadPICStraight(index, 64, i, j, k, gyroAphi);
            }

            B2HAllocator.releaseHostArrays(gyroLr, gyroLphi, gyroAr, gyroAphi);
        } else {

            double*** J_py_straight;
            double*** B_py_straight;

            B2HAllocator.allocateHostArrays(gridNx, gridNy, equilNz, J_py_straight, B_py_straight);

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {
                    for (int k = 0; k < equilNz; k++) {
                        J_py_straight[i][j][k] = J_py[i][j][k] - q[i][0][0] * J_pz[i][j][k];
                        B_py_straight[i][j][k] = B_py[i][j][k] - q[i][0][0] * B_pz[i][j][k];
                    }
                }
            }

            for (int index = 0; index < cellNy * cellNxz; index++) {

                int i = (index / cellNz) % cellNx;
                int j = index / cellNxz;
                int k = index % cellNz;

                loadPICStraight(index, 0, i, j, k, J);
                loadPICStraight(index, 8, i, j, k, B);
                loadPICStraight(index, 16, i, j, k, J_px);
                loadPICStraight(index, 24, i, j, k, J_py_straight);
                loadPICStraight(index, 32, i, j, k, J_pz);
                loadPICStraight(index, 40, i, j, k, B_px);
                loadPICStraight(index, 48, i, j, k, B_py_straight);
                loadPICStraight(index, 56, i, j, k, B_pz);

                loadPICAligned(index, 64, i, j, k, SFAcovxy);
                loadPICAligned(index, 72, i, j, k, SFAcovxz);
                loadPICAligned(index, 80, i, j, k, SFAcovyy);
                loadPICAligned(index, 88, i, j, k, SFAcovyz);
                loadPICAligned(index, 96, i, j, k, SFAcovzz);
                loadPICAligned(index, 104, i, j, k, SFAcovxy_py);
                loadPICAligned(index, 112, i, j, k, SFAcovxy_pz);
                loadPICAligned(index, 120, i, j, k, SFAcovxz_py);
                loadPICAligned(index, 128, i, j, k, SFAcovxz_pz);
                loadPICAligned(index, 136, i, j, k, SFAcovyy_px);
                loadPICAligned(index, 144, i, j, k, SFAcovyy_pz);
                loadPICAligned(index, 152, i, j, k, SFAcovyz_px);
                loadPICAligned(index, 160, i, j, k, SFAcovyz_py);
                loadPICAligned(index, 168, i, j, k, SFAcovyz_pz);
                loadPICAligned(index, 176, i, j, k, SFAcovzz_px);
                loadPICAligned(index, 184, i, j, k, SFAcovzz_py);
                loadPICAligned(index, 192, i, j, k, SFAcovxx);

                loadPICStraight(index, 200, i, j, k, R_py);
                loadPICStraight(index, 208, i, j, k, Z_py);
                loadPICStraight(index, 216, i, j, k, R_pz);
                loadPICStraight(index, 224, i, j, k, Z_pz);
                loadPICStraight(index, 232, i, j, k, R);
                loadPICStraight(index, 240, i, j, k, Z);
                loadPICStraight(index, 248, i, j, k, R_px);
                loadPICStraight(index, 256, i, j, k, Z_px);
            }

            B2HAllocator.releaseHostArrays(J_py_straight, B_py_straight);
        }

        if (hostId == 0) {
            logDone();
        }
    }
    void loadMHDPerturbation(std::string file) {

        logStart("Load MHD perturbation.");

        std::ifstream input;
        size_t bytes;
        size_t length;

        input.open(file, std::ios::in | std::ios::binary);
        input.seekg(0, std::ios::end);
        bytes = input.tellg();
        length = bytes / sizeof(double);
        std::vector<double> binaryData(length);
        input.seekg(0, std::ios::beg);
        input.read(reinterpret_cast<char*>(&binaryData[0]), bytes);
        input.close();

        for (int j = 0; j < gridNy; j++) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 0; k < gridNz; k++) {
                    h_Phi[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 0 * gridNy * gridNxz];
                    h_A[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 1 * gridNy * gridNxz];
                    h_dNe[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 2 * gridNy * gridNxz];
                    h_dTe[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 3 * gridNy * gridNxz];
                    h_dP[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 4 * gridNy * gridNxz];
                    h_globalPi[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 5 * gridNy * gridNxz];
                    h_globalPa[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 6 * gridNy * gridNxz];
                    h_globalPb[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 7 * gridNy * gridNxz];
                    h_globalNi[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 8 * gridNy * gridNxz];
                    h_globalNa[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 9 * gridNy * gridNxz];
                    h_globalNb[j + gridGhost][i][k] = binaryData[j * gridNxz + i * gridNz + k + 10 * gridNy * gridNxz];
                }
            }
        }

        if (hostId == 0) {
            logDone();
        }
    }
    template <int leftN, int rightN>
    void computeMHDPerturbation(int radialIndex, mhdReal width, mhdReal amplitude, std::string initialDir) {

        logStart("Load MHD perturbation.");

        const mhdReal xCenter = (radialIndex - 1) * gridDx;
        const mhdReal sigma2 = 2.0 * width * width;
        const mhdReal qCenter = q[radialIndex - 1][0][0];
        const mhdReal qRounded = std::round(qCenter * 10.0) / 10.0;

        const int primaryN = rightN * tubes;
        const int primaryM = static_cast<int>(std::round(primaryN * qRounded));

        for (int j = 0; j < gridNy; j++) {
            const mhdReal y = ((j + 0.5) / gridNy) * 2.0 * PI - PI;
            for (int i = 1; i < gridNx - 1; i++) {
                const mhdReal x = i * gridDx;
                const mhdReal gaussian = std::exp(-(x - xCenter) * (x - xCenter) / sigma2);
                for (int k = 0; k < gridNz; k++) {
                    const mhdReal z = ((k + 0.5) / gridNz) * 2.0 * PI / tubes - PI / tubes;

                    mhdReal disturb = amplitude * gaussian * std::cos(primaryM * y - primaryN * z);

                    if constexpr (leftN != rightN) {
                        for (int n = leftN * tubes; n < rightN * tubes; n += tubes) {
                            const int m = static_cast<int>(std::round(n * qRounded));
                            const mhdReal shiftY = 2.0 * PI / primaryM * m;
                            const mhdReal shiftZ = 2.0 * PI / primaryN * n;
                            disturb += amplitude * gaussian * std::cos(m * (y + shiftY) - n * (z + shiftZ));
                        }
                    }

                    h_Phi[j + gridGhost][i][k] = disturb;
                }
            }
        }

        if (hostId == 0) {
            std::vector<mhdReal> buf(gridNy * gridNxz * 11, 0);
            for (int j = 0; j < gridNy; j++)
                for (int i = 0; i < gridNx; i++)
                    for (int k = 0; k < gridNz; k++)
                        buf[j * gridNxz + i * gridNz + k + 0 * gridNy * gridNxz] = h_Phi[j + gridGhost][i][k];

            std::ofstream output(initialDir + "/MHDContinue_0.bin", std::ios::out | std::ios::binary);
            output.write(reinterpret_cast<char*>(buf.data()), sizeof(mhdReal) * buf.size());
            output.close();

            logDone();
        }
    }
    void compressCoefficient() {

        logStart("Compress coefficient in shifted metric coordinate.");

        /*---------------------Thermal Pressure-----------------------*/

        std::vector<std::vector<std::vector<double>>> P(
            gridNx, std::vector<std::vector<double>>(gridNy, std::vector<double>(equilNz)));

        std::vector<std::vector<std::vector<double>>> P_px(
            gridNx, std::vector<std::vector<double>>(gridNy, std::vector<double>(equilNz)));

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < equilNz; k++) {

                    P[i][j][k] = Pi[i][j][k] + Pe[i][j][k];
                    P_px[i][j][k] = Pi_px[i][j][k] + Pe_px[i][j][k];
                }
            }
        }

        if (NFP == 1) {

            /*---------------------------Linear---------------------------*/

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {

                    // Vorticity

                    h_A_w[j][i][0] =
                        std::pow(B[i][j][0], -2.0) * std::pow(J[i][j][0], -1.0) *
                        (B[i][j][0] * gcovyz[i][j][0] *
                             (Bny_py[i][j][0] * JpB_px[i][j][0] + (-1.0) * Bny_px[i][j][0] * JpB_py[i][j][0]) +
                         Bny[i][j][0] * (gcovyz[i][j][0] * ((-1.0) * B_py[i][j][0] * JpB_px[i][j][0] +
                                                            B_px[i][j][0] * JpB_py[i][j][0]) +
                                         B[i][j][0] * (gcovyz_py[i][j][0] * JpB_px[i][j][0] +
                                                       (-1.0) * gcovyz_px[i][j][0] * JpB_py[i][j][0])));
                    h_A_px_w[j][i][0] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * JpB_py[i][j][0];
                    h_A_py_w[j][i][0] = std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * JpB_px[i][j][0];
                    h_A_pz_w[j][i][0] =
                        std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * std::pow(J[i][j][0], -1.0) *
                        ((-1.0) * gcovyy[i][j][0] * JpB_px[i][j][0] + gcovxy[i][j][0] * JpB_py[i][j][0]);

                    h_dJpB_w[j][i][0] = 0.0;
                    h_dJpB_px_w[j][i][0] = 0.0;
                    h_dJpB_py_w[j][i][0] = Bny[i][j][0];
                    h_dJpB_pz_w[j][i][0] = 0.0;

                    h_dP_w[j][i][0] = 0.0;
                    h_dP_px_w[j][i][0] =
                        std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_dP_py_w[j][i][0] =
                        std::pow(B[i][j][0], -4.0) *
                        (B[i][j][0] * Bny[i][j][0] * B_px[i][j][0] * gcovyz[i][j][0] +
                         (-1.0) * std::pow(B[i][j][0], 2.0) *
                             (Bny_px[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_px[i][j][0]) +
                         std::pow(Bny[i][j][0], 3.0) *
                             ((gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0]) * gcovyz[i][j][0] +
                              gcovyy[i][j][0] * gcovyz_px[i][j][0] + (-1.0) * gcovxy[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_dP_pz_w[j][i][0] =
                        std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * ((-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] + Bny_px[i][j][0] * gcovyy[i][j][0]) +
                         Bny[i][j][0] * (B_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * B_px[i][j][0] * gcovyy[i][j][0] +
                                         B[i][j][0] * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0);

                    h_w_py_w[j][i][0] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * std::pow(Ni[i][j][0], -1.0) * Pi_px[i][j][0] *
                                        std::pow(NormQE, -1.0);
                    h_w_pz_w[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * std::pow(Ni[i][j][0], -1.0) * Pi_px[i][j][0] *
                                        std::pow(NormQE, -1.0);
                    h_w_Phi[j][i][0] = -std::pow(Rho[i][j][0], 2.0) * std::pow(Va[i][j][0], 2.0);

                    h_wdPAdJpB2w[j][i][0 * 10 + 0] = h_w_py_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 1] = h_w_pz_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 2] = h_dP_px_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 3] = h_dP_py_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 4] = h_dP_pz_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 5] = h_A_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 6] = h_A_px_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 7] = h_A_py_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 8] = h_A_pz_w[j][i][0];
                    h_wdPAdJpB2w[j][i][0 * 10 + 9] = h_dJpB_py_w[j][i][0];

                    // Poisson Equation

                    h_Phi_w[j][i][0] = 0.0;
                    h_Phi_px_w[j][i][0] =
                        std::pow(Va[i][j][0], -3.0) *
                        (std::pow(J[i][j][0], -1.0) *
                             ((gconxx_px[i][j][0] + gconxy_py[i][j][0]) * J[i][j][0] + gconxx[i][j][0] * J_px[i][j][0] +
                              gconxy[i][j][0] * J_py[i][j][0]) *
                             Va[i][j][0] +
                         (-2.0) * (gconxx[i][j][0] * Va_px[i][j][0] + gconxy[i][j][0] * Va_py[i][j][0]));
                    h_Phi_pz_w[j][i][0] =
                        std::pow(Va[i][j][0], -3.0) *
                        (std::pow(J[i][j][0], -1.0) *
                             ((gconxz_px[i][j][0] + gconyz_py[i][j][0]) * J[i][j][0] + gconxz[i][j][0] * J_px[i][j][0] +
                              gconyz[i][j][0] * J_py[i][j][0]) *
                             Va[i][j][0] +
                         (-2.0) * (gconxz[i][j][0] * Va_px[i][j][0] + gconyz[i][j][0] * Va_py[i][j][0]));
                    h_Phi_px2_w[j][i][0] = gconxx[i][j][0] * std::pow(Va[i][j][0], -2.0);
                    h_Phi_pxz_w[j][i][0] = 2.0 * gconxz[i][j][0] * std::pow(Va[i][j][0], -2.0);
                    h_Phi_pz2_w[j][i][0] = gconzz[i][j][0] * std::pow(Va[i][j][0], -2.0);
                    h_Phi2w[j][i][0 * 5 + 0] = h_Phi_px_w[j][i][0];
                    h_Phi2w[j][i][0 * 5 + 1] = h_Phi_pz_w[j][i][0];
                    h_Phi2w[j][i][0 * 5 + 2] = h_Phi_px2_w[j][i][0];
                    h_Phi2w[j][i][0 * 5 + 3] = h_Phi_pxz_w[j][i][0];
                    h_Phi2w[j][i][0 * 5 + 4] = h_Phi_pz2_w[j][i][0];

                    // Perturbed Parallel Current

                    h_A_dJpB[j][i][0] = std::pow(B[i][j][0], -3.0) * std::pow(J[i][j][0], -1.0) *
                                        (B[i][j][0] * B_px2[i][j][0] * gconxx[i][j][0] * J[i][j][0] +
                                         2.0 * B_px[i][j][0] * B_py[i][j][0] * gconxy[i][j][0] * J[i][j][0] +
                                         B[i][j][0] * B_px[i][j][0] *
                                             (gconxx_px[i][j][0] * J[i][j][0] + gconxy_py[i][j][0] * J[i][j][0] +
                                              gconxx[i][j][0] * J_px[i][j][0] + gconxy[i][j][0] * J_py[i][j][0]));
                    h_A_px_dJpB[j][i][0] = (-1.0) * std::pow(B[i][j][0], -2.0) *
                                           (2.0 * B_py[i][j][0] * gconxy[i][j][0] +
                                            B[i][j][0] * std::pow(J[i][j][0], -1.0) *
                                                ((gconxx_px[i][j][0] + gconxy_py[i][j][0]) * J[i][j][0] +
                                                 gconxx[i][j][0] * J_px[i][j][0] + gconxy[i][j][0] * J_py[i][j][0]));
                    h_A_pz_dJpB[j][i][0] = (-1.0) * std::pow(B[i][j][0], -2.0) *
                                           (2.0 * B_py[i][j][0] * gconyz[i][j][0] +
                                            B[i][j][0] * std::pow(J[i][j][0], -1.0) *
                                                ((gconxz_px[i][j][0] + gconyz_py[i][j][0]) * J[i][j][0] +
                                                 gconxz[i][j][0] * J_px[i][j][0] + gconyz[i][j][0] * J_py[i][j][0]));
                    h_A_px2_dJpB[j][i][0] = (-1.0) * std::pow(B[i][j][0], -1.0) * gconxx[i][j][0];
                    h_A_pxz_dJpB[j][i][0] = (-2.0) * std::pow(B[i][j][0], -1.0) * gconxz[i][j][0];
                    h_A_pz2_dJpB[j][i][0] = (-1.0) * std::pow(B[i][j][0], -1.0) * gconzz[i][j][0];
                    h_A2dJpB[j][i][0 * 6 + 0] = h_A_dJpB[j][i][0];
                    h_A2dJpB[j][i][0 * 6 + 1] = h_A_px_dJpB[j][i][0];
                    h_A2dJpB[j][i][0 * 6 + 2] = h_A_pz_dJpB[j][i][0];
                    h_A2dJpB[j][i][0 * 6 + 3] = h_A_px2_dJpB[j][i][0];
                    h_A2dJpB[j][i][0 * 6 + 4] = h_A_pxz_dJpB[j][i][0];
                    h_A2dJpB[j][i][0 * 6 + 5] = h_A_pz2_dJpB[j][i][0];

                    // Parallel Resistive

                    h_A_resistive[j][i][0] = h_A_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef + 1.0;
                    h_A_px_resistive[j][i][0] = h_A_px_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef;
                    h_A_pz_resistive[j][i][0] = h_A_pz_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef;
                    h_A_px2_resistive[j][i][0] = h_A_px2_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef;
                    h_A_pxz_resistive[j][i][0] = h_A_pxz_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef;
                    h_A_pz2_resistive[j][i][0] = h_A_pz2_dJpB[j][i][0] * B[i][j][0] * dt * nablaPerp2A.coef;

                    // Perpendicular Dissipation

                    h_F_perp2[j][i][0] = 1.0;
                    h_F_px_perp2[j][i][0] = (1.0) * std::pow(J[i][j][0], -1.0) *
                                            ((gconxx_px[i][j][0] + gconxy_py[i][j][0]) * J[i][j][0] +
                                             gconxx[i][j][0] * J_px[i][j][0] + gconxy[i][j][0] * J_py[i][j][0]);
                    h_F_pz_perp2[j][i][0] = (1.0) * std::pow(J[i][j][0], -1.0) *
                                            ((gconxz_px[i][j][0] + gconyz_py[i][j][0]) * J[i][j][0] +
                                             gconxz[i][j][0] * J_px[i][j][0] + gconyz[i][j][0] * J_py[i][j][0]);
                    h_F_px2_perp2[j][i][0] = (1.0) * gconxx[i][j][0];
                    h_F_pxz_perp2[j][i][0] = (2.0) * gconxz[i][j][0];
                    h_F_pz2_perp2[j][i][0] = (1.0) * gconzz[i][j][0];
                    h_F2perp2[j][i][0 * 5 + 0] = h_F_px_perp2[j][i][0];
                    h_F2perp2[j][i][0 * 5 + 1] = h_F_pz_perp2[j][i][0];
                    h_F2perp2[j][i][0 * 5 + 2] = h_F_px2_perp2[j][i][0];
                    h_F2perp2[j][i][0 * 5 + 3] = h_F_pxz_perp2[j][i][0];
                    h_F2perp2[j][i][0 * 5 + 4] = h_F_pz2_perp2[j][i][0];

                    // Perturbed Parallel Vector Potential

                    h_Phi_A[j][i][0] = 0.0;
                    h_Phi_px_A[j][i][0] = 0.0;
                    h_Phi_py_A[j][i][0] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0];
                    h_Phi_pz_A[j][i][0] = 0.0;

                    h_dNe_A[j][i][0] = 0.0;
                    h_dNe_px_A[j][i][0] = 0.0;
                    h_dNe_py_A[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] *
                                          std::pow(Ne[i][j][0], -1.0) * Te[i][j][0] * std::pow(NormQE, -1.0);
                    h_dNe_pz_A[j][i][0] = 0.0;

                    h_A_A[j][i][0] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Ne_px[i][j][0] * Te[i][j][0] *
                        std::pow(NormQE, -1.0);
                    h_A_px_A[j][i][0] = 0.0;
                    h_A_py_A[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Ne_px[i][j][0] *
                                        Te[i][j][0] * std::pow(NormQE, -1.0);
                    h_A_pz_A[j][i][0] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                        std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Ne_px[i][j][0] *
                                        Te[i][j][0] * std::pow(NormQE, -1.0);

                    h_APhidNe2A[j][i][0 * 5 + 0] = h_A_A[j][i][0];
                    h_APhidNe2A[j][i][0 * 5 + 1] = h_A_py_A[j][i][0];
                    h_APhidNe2A[j][i][0 * 5 + 2] = h_A_pz_A[j][i][0];
                    h_APhidNe2A[j][i][0 * 5 + 3] = h_Phi_py_A[j][i][0];
                    h_APhidNe2A[j][i][0 * 5 + 4] = h_dNe_py_A[j][i][0];

                    // Perturbed Density

                    h_Phi_dNe[j][i][0] = 0.0;
                    h_Phi_px_dNe[j][i][0] =
                        (-1.0) * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-2.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * Ne[i][j][0];
                    h_Phi_py_dNe[j][i][0] =
                        std::pow(B[i][j][0], -3.0) * std::pow(J[i][j][0], -1.0) *
                        (B[i][j][0] * Bny_px[i][j][0] * gcovyz[i][j][0] * Ne[i][j][0] +
                         Bny[i][j][0] *
                             (B[i][j][0] * gcovyz_px[i][j][0] * Ne[i][j][0] +
                              gcovyz[i][j][0] * ((-2.0) * B_px[i][j][0] * Ne[i][j][0] + B[i][j][0] * Ne_px[i][j][0])));
                    h_Phi_pz_dNe[j][i][0] =
                        std::pow(B[i][j][0], -3.0) * std::pow(J[i][j][0], -1.0) *
                        (B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * Bny_px[i][j][0] * gcovyy[i][j][0]) *
                             Ne[i][j][0] +
                         (-1.0) * Bny[i][j][0] *
                             (2.0 * B_py[i][j][0] * gcovxy[i][j][0] * Ne[i][j][0] +
                              (-2.0) * B_px[i][j][0] * gcovyy[i][j][0] * Ne[i][j][0] +
                              B[i][j][0] * (((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]) * Ne[i][j][0] +
                                            gcovyy[i][j][0] * Ne_px[i][j][0])));

                    h_dPe_dNe[j][i][0] = 0.0;
                    h_dPe_px_dNe[j][i][0] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-2.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_dPe_py_dNe[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                                            ((-1.0) * B[i][j][0] * Bny_px[i][j][0] * gcovyz[i][j][0] +
                                             Bny[i][j][0] * (2.0 * B_px[i][j][0] * gcovyz[i][j][0] +
                                                             (-1.0) * B[i][j][0] * gcovyz_px[i][j][0])) *
                                            std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_dPe_pz_dNe[j][i][0] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * ((-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] + Bny_px[i][j][0] * gcovyy[i][j][0]) +
                         Bny[i][j][0] *
                             (2.0 * B_py[i][j][0] * gcovxy[i][j][0] + (-2.0) * B_px[i][j][0] * gcovyy[i][j][0] +
                              B[i][j][0] * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);

                    h_dJpB_dNe[j][i][0] = 0.0;
                    h_dJpB_px_dNe[j][i][0] = 0.0;
                    h_dJpB_py_dNe[j][i][0] = Bny[i][j][0] * std::pow(NormQE, -1.0);
                    h_dJpB_pz_dNe[j][i][0] = 0.0;

                    h_A_dNe[j][i][0] =
                        std::pow(B[i][j][0], -2.0) * std::pow(J[i][j][0], -1.0) *
                        (B[i][j][0] * gcovyz[i][j][0] *
                             (Bny_py[i][j][0] * JpB_px[i][j][0] + (-1.0) * Bny_px[i][j][0] * JpB_py[i][j][0]) +
                         Bny[i][j][0] * (gcovyz[i][j][0] * ((-1.0) * B_py[i][j][0] * JpB_px[i][j][0] +
                                                            B_px[i][j][0] * JpB_py[i][j][0]) +
                                         B[i][j][0] * (gcovyz_py[i][j][0] * JpB_px[i][j][0] +
                                                       (-1.0) * gcovyz_px[i][j][0] * JpB_py[i][j][0]))) *
                        std::pow(NormQE, -1.0);
                    h_A_px_dNe[j][i][0] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                          std::pow(J[i][j][0], -1.0) * JpB_py[i][j][0] * std::pow(NormQE, -1.0);
                    h_A_py_dNe[j][i][0] = std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                          std::pow(J[i][j][0], -1.0) * JpB_px[i][j][0] * std::pow(NormQE, -1.0);
                    h_A_pz_dNe[j][i][0] =
                        std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * std::pow(J[i][j][0], -1.0) *
                        ((-1.0) * gcovyy[i][j][0] * JpB_px[i][j][0] + gcovxy[i][j][0] * JpB_py[i][j][0]) *
                        std::pow(NormQE, -1.0);

                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 0] = h_dPe_px_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 1] = h_dPe_py_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 2] = h_dPe_pz_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 3] = h_Phi_px_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 4] = h_Phi_py_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 5] = h_Phi_pz_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 6] = h_A_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 7] = h_A_px_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 8] = h_A_py_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 9] = h_A_pz_dNe[j][i][0];
                    h_dPePhiAdJpB2dNe[j][i][0 * 11 + 10] = h_dJpB_py_dNe[j][i][0];

                    // Perturbed Temperature

                    h_Phi_dTe[j][i][0] = 0.0;
                    h_Phi_px_dTe[j][i][0] = 0.0;
                    h_Phi_py_dTe[j][i][0] = std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * Te_px[i][j][0];
                    h_Phi_pz_dTe[j][i][0] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * Te_px[i][j][0];

                    h_dTe_dTe[j][i][0] = 0.0;
                    h_dTe_px_dTe[j][i][0] = 0.0;
                    h_dTe_py_dTe[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Ne_px[i][j][0] *
                                            Te[i][j][0] * std::pow(NormQE, -1.0);
                    h_dTe_pz_dTe[j][i][0] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Ne_px[i][j][0] *
                                            Te[i][j][0] * std::pow(NormQE, -1.0);

                    h_dNe_dTe[j][i][0] = 0.0;
                    h_dNe_px_dTe[j][i][0] = 0.0;
                    h_dNe_py_dTe[j][i][0] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Te[i][j][0] *
                                            Te_px[i][j][0] * std::pow(NormQE, -1.0);
                    h_dNe_pz_dTe[j][i][0] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                            std::pow(J[i][j][0], -1.0) * std::pow(Ne[i][j][0], -1.0) * Te[i][j][0] *
                                            Te_px[i][j][0] * std::pow(NormQE, -1.0);

                    h_PhidTedNe2dTe[j][i][0 * 6 + 0] = h_Phi_py_dTe[j][i][0];
                    h_PhidTedNe2dTe[j][i][0 * 6 + 1] = h_Phi_pz_dTe[j][i][0];
                    h_PhidTedNe2dTe[j][i][0 * 6 + 2] = h_dTe_py_dTe[j][i][0];
                    h_PhidTedNe2dTe[j][i][0 * 6 + 3] = h_dTe_pz_dTe[j][i][0];
                    h_PhidTedNe2dTe[j][i][0 * 6 + 4] = h_dNe_py_dTe[j][i][0];
                    h_PhidTedNe2dTe[j][i][0 * 6 + 5] = h_dNe_pz_dTe[j][i][0];

                    // Single Fluid Pressure

                    h_Phi_dP[j][i][0] = 0.0;
                    h_Phi_px_dP[j][i][0] =
                        -2.0 * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * P[i][j][0] * Gamma;
                    h_Phi_py_dP[j][i][0] =
                        std::pow(B[i][j][0], -4.0) * std::pow(J[i][j][0], -1.0) *
                        ((-2.0) * B[i][j][0] * Bny[i][j][0] * B_px[i][j][0] * gcovyz[i][j][0] * P[i][j][0] * Gamma +
                         2.0 * std::pow(Bny[i][j][0], 3.0) *
                             (((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]) * gcovyz[i][j][0] -
                              gcovyy[i][j][0] * gcovyz_px[i][j][0] + gcovxy[i][j][0] * gcovyz_py[i][j][0]) *
                             P[i][j][0] * Gamma +
                         std::pow(B[i][j][0], 2.0) * (2.0 * Bny[i][j][0] * gcovyz_px[i][j][0] * P[i][j][0] * Gamma +
                                                      gcovyz[i][j][0] * (Bny[i][j][0] * P_px[i][j][0] +
                                                                         2.0 * Bny_px[i][j][0] * P[i][j][0] * Gamma)));
                    h_Phi_pz_dP[j][i][0] =
                        std::pow(B[i][j][0], -3.0) * std::pow(J[i][j][0], -1.0) *
                        (2.0 * B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] - Bny_px[i][j][0] * gcovyy[i][j][0]) *
                             P[i][j][0] * Gamma -
                         Bny[i][j][0] * (2.0 * B_py[i][j][0] * gcovxy[i][j][0] * P[i][j][0] * Gamma -
                                         2.0 * B_px[i][j][0] * gcovyy[i][j][0] * P[i][j][0] * Gamma +
                                         B[i][j][0] * (gcovyy[i][j][0] * P_px[i][j][0] +
                                                       2.0 * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]) *
                                                           P[i][j][0] * Gamma)));

                    h_Phi2dP[j][i][0 * 3 + 0] = h_Phi_px_dP[j][i][0];
                    h_Phi2dP[j][i][0 * 3 + 1] = h_Phi_py_dP[j][i][0];
                    h_Phi2dP[j][i][0 * 3 + 2] = h_Phi_pz_dP[j][i][0];

                    // Equilibrium Density and Temperature

                    h_Ne0[j][i][0] = Ne[i][j][0];
                    h_Te0[j][i][0] = Te[i][j][0];
                    h_Ne0_px[j][i][0] = Ne_px[i][j][0];
                    h_Te0_px[j][i][0] = Te_px[i][j][0];
                }
            }

            /*-------------------------Nonlinear--------------------------*/

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {

                    // Vorticity

                    h_wPhi_w[j][i][0 * 6 + 0] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_wPhi_w[j][i][0 * 6 + 1] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);
                    h_wPhi_w[j][i][0 * 6 + 2] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);
                    h_wPhi_w[j][i][0 * 6 + 3] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_wPhi_w[j][i][0 * 6 + 4] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_wPhi_w[j][i][0 * 6 + 5] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);

                    h_AdJpB_w[j][i][0 * 9 + 0] =
                        std::pow(B[i][j][0], -2.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 1] =
                        std::pow(B[i][j][0], -2.0) *
                        (Bny[i][j][0] * B_px[i][j][0] * gcovyz[i][j][0] +
                         (-1.0) * B[i][j][0] *
                             (Bny_px[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_px[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 2] =
                        std::pow(B[i][j][0], -2.0) *
                        (Bny[i][j][0] * (B_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * B_px[i][j][0] * gcovyy[i][j][0]) +
                         B[i][j][0] * ((-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] + Bny_px[i][j][0] * gcovyy[i][j][0] +
                                       Bny[i][j][0] * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 3] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                                 std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 4] =
                        std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 5] =
                        std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 6] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovxy[i][j][0] *
                                                 std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 7] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                                 std::pow(J[i][j][0], -1.0);
                    h_AdJpB_w[j][i][0 * 9 + 8] =
                        std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);

                    // Perturbed Parallel Vector Potential

                    h_PhiA_A[j][i][0 * 9 + 0] =
                        std::pow(B[i][j][0], -3.0) *
                        (Bny[i][j][0] * B_py[i][j][0] * gcovyz[i][j][0] +
                         (-1.0) * B[i][j][0] *
                             (Bny_py[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 1] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 2] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 3] =
                        std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_px[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_px[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_px[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 4] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 5] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 6] =
                        std::pow(B[i][j][0], -3.0) *
                        (Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovxy[i][j][0] + B_px[i][j][0] * gcovyy[i][j][0]) +
                         B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * Bny_px[i][j][0] * gcovyy[i][j][0] +
                                       Bny[i][j][0] * (gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 7] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                                std::pow(J[i][j][0], -1.0);
                    h_PhiA_A[j][i][0 * 9 + 8] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);

                    h_NeA_A[j][i][0 * 9 + 0] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) * std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 1] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 2] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 3] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (Bny[i][j][0] * B_px[i][j][0] * gcovyz[i][j][0] +
                         (-1.0) * B[i][j][0] *
                             (Bny_px[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_px[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) * std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 4] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 5] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 6] =
                        (1.0 / 2.0) * std::pow(B[i][j][0], -3.0) *
                        (Bny[i][j][0] * (B_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * B_px[i][j][0] * gcovyy[i][j][0]) +
                         B[i][j][0] * ((-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] + Bny_px[i][j][0] * gcovyy[i][j][0] +
                                       Bny[i][j][0] * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) * std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 7] = (1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];
                    h_NeA_A[j][i][0 * 9 + 8] = (-1.0 / 2.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                               gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0) *
                                               std::pow(Ne[i][j][0], -1.0) * Te[i][j][0];

                    // Perturbed Density

                    h_AdJpB_dNe[j][i][0 * 9 + 0] =
                        std::pow(B[i][j][0], -2.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 1] =
                        std::pow(B[i][j][0], -2.0) *
                        (Bny[i][j][0] * B_px[i][j][0] * gcovyz[i][j][0] +
                         (-1.0) * B[i][j][0] *
                             (Bny_px[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_px[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 2] =
                        std::pow(B[i][j][0], -2.0) *
                        (Bny[i][j][0] * (B_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * B_px[i][j][0] * gcovyy[i][j][0]) +
                         B[i][j][0] * ((-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] + Bny_px[i][j][0] * gcovyy[i][j][0] +
                                       Bny[i][j][0] * ((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 3] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] *
                                                   gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0) *
                                                   std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 4] = std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyy[i][j][0] *
                                                   std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 5] = std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovyz[i][j][0] *
                                                   std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 6] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] *
                                                   gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0) *
                                                   std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 7] = (-1.0) * std::pow(B[i][j][0], -1.0) * Bny[i][j][0] *
                                                   gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0) *
                                                   std::pow(NormQE, -1.0);
                    h_AdJpB_dNe[j][i][0 * 9 + 8] = std::pow(B[i][j][0], -1.0) * Bny[i][j][0] * gcovxy[i][j][0] *
                                                   std::pow(J[i][j][0], -1.0) * std::pow(NormQE, -1.0);

                    h_dNePhi_dNe[j][i][0 * 9 + 0] = std::pow(B[i][j][0], -3.0) *
                                                    ((-1.0) * B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                                                     Bny[i][j][0] * (2.0 * B_py[i][j][0] * gcovyz[i][j][0] +
                                                                     (-1.0) * B[i][j][0] * gcovyz_py[i][j][0])) *
                                                    std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 1] =
                        std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_px[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-2.0) * B_px[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_px[i][j][0])) *
                        std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 2] =
                        std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * Bny_px[i][j][0] * gcovyy[i][j][0]) +
                         Bny[i][j][0] *
                             ((-2.0) * B_py[i][j][0] * gcovxy[i][j][0] + 2.0 * B_px[i][j][0] * gcovyy[i][j][0] +
                              B[i][j][0] * (gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 3] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 4] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                    gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 5] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                    gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 6] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 7] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dNePhi_dNe[j][i][0 * 9 + 8] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                    gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);

                    // Perturbed Temperature

                    h_PhiTe_dTe[j][i][0 * 6 + 0] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                   gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiTe_dTe[j][i][0 * 6 + 1] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiTe_dTe[j][i][0 * 6 + 2] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiTe_dTe[j][i][0 * 6 + 3] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                   gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiTe_dTe[j][i][0 * 6 + 4] = (-1.0) * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] *
                                                   gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_PhiTe_dTe[j][i][0 * 6 + 5] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);

                    h_PhiTeA_dTe[j][i][0 * 18 + 0] =
                        std::pow(B[i][j][0], -4.0) *
                        (gcovyz[i][j][0] * (B[i][j][0] * Bny_px[i][j][0] * gcovyz[i][j][0] +
                                            Bny[i][j][0] * ((-1.0) * B_px[i][j][0] * gcovyz[i][j][0] +
                                                            B[i][j][0] * gcovyz_px[i][j][0])) +
                         gcovxz[i][j][0] *
                             (Bny[i][j][0] * B_py[i][j][0] * gcovyz[i][j][0] +
                              (-1.0) * B[i][j][0] *
                                  (Bny_py[i][j][0] * gcovyz[i][j][0] + Bny[i][j][0] * gcovyz_py[i][j][0])) +
                         (Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovxy[i][j][0] + B_px[i][j][0] * gcovyy[i][j][0]) +
                          B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] + (-1.0) * Bny_px[i][j][0] * gcovyy[i][j][0] +
                                        Bny[i][j][0] * (gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0]))) *
                             gcovzz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 1] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (std::pow(gcovyz[i][j][0], 2.0) + (-1.0) * gcovyy[i][j][0] * gcovzz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 2] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * gcovxz[i][j][0] * gcovyz[i][j][0] + gcovxy[i][j][0] * gcovzz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 3] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (gcovxz[i][j][0] * gcovyy[i][j][0] + (-1.0) * gcovxy[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 4] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]) * gcovyz[i][j][0] +
                         (-1.0) * gcovyy[i][j][0] * gcovyz_px[i][j][0] + gcovxy[i][j][0] * gcovyz_py[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 5] =
                        std::pow(B[i][j][0], -4.0) *
                        (Bny[i][j][0] * (B_px[i][j][0] * std::pow(gcovyz[i][j][0], 2.0) +
                                         (-1.0) * B[i][j][0] * gcovyz[i][j][0] * gcovyz_px[i][j][0] +
                                         gcovxz[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] +
                                                            B[i][j][0] * gcovyz_py[i][j][0]) +
                                         B_py[i][j][0] * gcovxy[i][j][0] * gcovzz[i][j][0] +
                                         (-1.0) * B[i][j][0] * gcovxy_py[i][j][0] * gcovzz[i][j][0] +
                                         (-1.0) * B_px[i][j][0] * gcovyy[i][j][0] * gcovzz[i][j][0] +
                                         B[i][j][0] * gcovyy_px[i][j][0] * gcovzz[i][j][0]) +
                         B[i][j][0] * (Bny_py[i][j][0] * gcovxz[i][j][0] * gcovyz[i][j][0] +
                                       (-1.0) * Bny_py[i][j][0] * gcovxy[i][j][0] * gcovzz[i][j][0] +
                                       Bny_px[i][j][0] * ((-1.0) * std::pow(gcovyz[i][j][0], 2.0) +
                                                          gcovyy[i][j][0] * gcovzz[i][j][0]))) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 6] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * std::pow(gcovyz[i][j][0], 2.0) + gcovyy[i][j][0] * gcovzz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 7] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (gcovxz[i][j][0] * gcovyz[i][j][0] + (-1.0) * gcovxy[i][j][0] * gcovzz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 8] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * gcovxz[i][j][0] * gcovyy[i][j][0] + gcovxy[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 9] =
                        std::pow(B[i][j][0], -4.0) *
                        (B[i][j][0] * ((-1.0) * Bny_px[i][j][0] * gcovxz[i][j][0] * gcovyy[i][j][0] +
                                       (-1.0) * Bny_py[i][j][0] * gcovxx[i][j][0] * gcovyz[i][j][0] +
                                       gcovxy[i][j][0] *
                                           (Bny_py[i][j][0] * gcovxz[i][j][0] + Bny_px[i][j][0] * gcovyz[i][j][0])) +
                         Bny[i][j][0] *
                             (gcovxz[i][j][0] * (B_px[i][j][0] * gcovyy[i][j][0] +
                                                 B[i][j][0] * (gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0])) +
                              (-1.0) * gcovxy[i][j][0] *
                                  (B_py[i][j][0] * gcovxz[i][j][0] + B_px[i][j][0] * gcovyz[i][j][0] +
                                   (-1.0) * B[i][j][0] * gcovyz_px[i][j][0]) +
                              gcovxx[i][j][0] *
                                  (B_py[i][j][0] * gcovyz[i][j][0] + (-1.0) * B[i][j][0] * gcovyz_py[i][j][0]))) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 10] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * gcovxz[i][j][0] * gcovyy[i][j][0] + gcovxy[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 11] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (gcovxy[i][j][0] * gcovxz[i][j][0] + (-1.0) * gcovxx[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 12] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * std::pow(gcovxy[i][j][0], 2.0) + gcovxx[i][j][0] * gcovyy[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 13] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0]) * gcovyz[i][j][0] +
                         gcovyy[i][j][0] * gcovyz_px[i][j][0] + (-1.0) * gcovxy[i][j][0] * gcovyz_py[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 14] =
                        std::pow(B[i][j][0], -4.0) *
                        (B[i][j][0] * (Bny_px[i][j][0] * gcovxz[i][j][0] * gcovyy[i][j][0] +
                                       Bny_py[i][j][0] * gcovxx[i][j][0] * gcovyz[i][j][0] +
                                       (-1.0) * gcovxy[i][j][0] *
                                           (Bny_py[i][j][0] * gcovxz[i][j][0] + Bny_px[i][j][0] * gcovyz[i][j][0])) +
                         Bny[i][j][0] *
                             ((-1.0) * gcovxz[i][j][0] *
                                  (B_px[i][j][0] * gcovyy[i][j][0] +
                                   B[i][j][0] * (gcovxy_py[i][j][0] + (-1.0) * gcovyy_px[i][j][0])) +
                              gcovxy[i][j][0] * (B_py[i][j][0] * gcovxz[i][j][0] + B_px[i][j][0] * gcovyz[i][j][0] +
                                                 (-1.0) * B[i][j][0] * gcovyz_px[i][j][0]) +
                              gcovxx[i][j][0] *
                                  ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0]))) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 15] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (gcovxz[i][j][0] * gcovyy[i][j][0] + (-1.0) * gcovxy[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 16] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        ((-1.0) * gcovxy[i][j][0] * gcovxz[i][j][0] + gcovxx[i][j][0] * gcovyz[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);
                    h_PhiTeA_dTe[j][i][0 * 18 + 17] =
                        std::pow(B[i][j][0], -3.0) * Bny[i][j][0] *
                        (std::pow(gcovxy[i][j][0], 2.0) + (-1.0) * gcovxx[i][j][0] * gcovyy[i][j][0]) *
                        std::pow(J[i][j][0], -2.0);

                    // Single Fluid Pressure

                    h_dPPhi_dP[j][i][0 * 9 + 0] =
                        -2.0 * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * Bny_py[i][j][0] * gcovyz[i][j][0] +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * Gamma;
                    h_dPPhi_dP[j][i][0 * 9 + 1] =
                        2.0 * std::pow(B[i][j][0], -4.0) *
                        (std::pow(B[i][j][0], 2.0) * Bny_px[i][j][0] * gcovyz[i][j][0] +
                         B[i][j][0] * Bny[i][j][0] *
                             ((-1.0) * B_px[i][j][0] * gcovyz[i][j][0] + B[i][j][0] * gcovyz_px[i][j][0]) +
                         std::pow(Bny[i][j][0], 3.0) *
                             (((-1.0) * gcovxy_py[i][j][0] + gcovyy_px[i][j][0]) * gcovyz[i][j][0] -
                              gcovyy[i][j][0] * gcovyz_px[i][j][0] + gcovxy[i][j][0] * gcovyz_py[i][j][0])) *
                        std::pow(J[i][j][0], -1.0) * Gamma;
                    h_dPPhi_dP[j][i][0 * 9 + 2] =
                        2.0 * std::pow(B[i][j][0], -3.0) *
                        (B[i][j][0] * (Bny_py[i][j][0] * gcovxy[i][j][0] - Bny_px[i][j][0] * gcovyy[i][j][0]) +
                         Bny[i][j][0] * ((-1.0) * B_py[i][j][0] * gcovxy[i][j][0] + B_px[i][j][0] * gcovyy[i][j][0] +
                                         B[i][j][0] * (gcovxy_py[i][j][0] - gcovyy_px[i][j][0]))) *
                        std::pow(J[i][j][0], -1.0) * Gamma;
                    h_dPPhi_dP[j][i][0 * 9 + 3] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dPPhi_dP[j][i][0 * 9 + 4] =
                        -1.0 * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dPPhi_dP[j][i][0 * 9 + 5] =
                        -1.0 * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyz[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dPPhi_dP[j][i][0 * 9 + 6] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dPPhi_dP[j][i][0 * 9 + 7] =
                        std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovyy[i][j][0] * std::pow(J[i][j][0], -1.0);
                    h_dPPhi_dP[j][i][0 * 9 + 8] =
                        -1.0 * std::pow(B[i][j][0], -2.0) * Bny[i][j][0] * gcovxy[i][j][0] * std::pow(J[i][j][0], -1.0);
                }
            }

        } else {

            /*---------------------------Linear---------------------------*/

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {
                    for (int k = 0; k < gridNz; k++) {

                        // Vorticity

                        h_A_w[j][i][k] =
                            std::pow(B[i][j][k], -2.0) * std::pow(J[i][j][k], -1.0) *
                            (B[i][j][k] * (gcovyz[i][j][k] * (Bny_py[i][j][k] * JpB_px[i][j][k] +
                                                              (-1.0) * Bny_px[i][j][k] * JpB_py[i][j][k]) +
                                           gcovyy[i][j][k] * ((-1.0) * Bny_pz[i][j][k] * JpB_px[i][j][k] +
                                                              Bny_px[i][j][k] * JpB_pz[i][j][k]) +
                                           gcovxy[i][j][k] * (Bny_pz[i][j][k] * JpB_py[i][j][k] +
                                                              (-1.0) * Bny_py[i][j][k] * JpB_pz[i][j][k])) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] * JpB_px[i][j][k] +
                                  (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] * JpB_px[i][j][k] +
                                  B_px[i][j][k] * gcovyz[i][j][k] * JpB_py[i][j][k] +
                                  (-1.0) * B_px[i][j][k] * gcovyy[i][j][k] * JpB_pz[i][j][k] +
                                  gcovxy[i][j][k] *
                                      ((-1.0) * B_pz[i][j][k] * JpB_py[i][j][k] + B_py[i][j][k] * JpB_pz[i][j][k]) +
                                  B[i][j][k] *
                                      ((-1.0) * gcovyy_pz[i][j][k] * JpB_px[i][j][k] +
                                       gcovyz_py[i][j][k] * JpB_px[i][j][k] + gcovxy_pz[i][j][k] * JpB_py[i][j][k] +
                                       (-1.0) * gcovyz_px[i][j][k] * JpB_py[i][j][k] +
                                       ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) * JpB_pz[i][j][k])));
                        h_A_px_w[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            ((-1.0) * gcovyz[i][j][k] * JpB_py[i][j][k] + gcovyy[i][j][k] * JpB_pz[i][j][k]);
                        h_A_py_w[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            (gcovyz[i][j][k] * JpB_px[i][j][k] + (-1.0) * gcovxy[i][j][k] * JpB_pz[i][j][k]);
                        h_A_pz_w[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            ((-1.0) * gcovyy[i][j][k] * JpB_px[i][j][k] + gcovxy[i][j][k] * JpB_py[i][j][k]);

                        h_dJpB_w[j][i][k] = 0.0;
                        h_dJpB_px_w[j][i][k] = 0.0;
                        h_dJpB_py_w[j][i][k] = Bny[i][j][k];
                        h_dJpB_pz_w[j][i][k] = 0.0;

                        h_dP_w[j][i][k] = 0.0;
                        h_dP_px_w[j][i][k] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_dP_py_w[j][i][k] =
                            std::pow(B[i][j][k], -4.0) *
                            (B[i][j][k] * Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k]) +
                             std::pow(B[i][j][k], 2.0) *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k])) +
                             std::pow(Bny[i][j][k], 3.0) *
                                 ((gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]) * gcovyz[i][j][k] +
                                  gcovyy[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]) +
                                  gcovxy[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_dP_pz_w[j][i][k] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_py[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyy[i][j][k]) +
                             Bny[i][j][k] *
                                 (B_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyy[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);

                        h_w_py_w[j][i][k] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] *
                                            std::pow(J[i][j][k], -1.0) * std::pow(Ni[i][j][k], -1.0) * Pi_px[i][j][k] *
                                            std::pow(NormQE, -1.0);
                        h_w_pz_w[j][i][k] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] *
                                            std::pow(J[i][j][k], -1.0) * std::pow(Ni[i][j][k], -1.0) * Pi_px[i][j][k] *
                                            std::pow(NormQE, -1.0);
                        h_w_Phi[j][i][k] = (-1.0) * std::pow(Rho[i][j][k], 2.0) * std::pow(Va[i][j][k], 2.0);

                        h_wdPAdJpB2w[j][i][k * 10 + 0] = h_w_py_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 1] = h_w_pz_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 2] = h_dP_px_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 3] = h_dP_py_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 4] = h_dP_pz_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 5] = h_A_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 6] = h_A_px_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 7] = h_A_py_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 8] = h_A_pz_w[j][i][k];
                        h_wdPAdJpB2w[j][i][k * 10 + 9] = h_dJpB_py_w[j][i][k];

                        // Poisson Equation

                        h_Phi_w[j][i][k] = 0.0;
                        h_Phi_px_w[j][i][k] =
                            std::pow(Va[i][j][k], -3.0) *
                            (std::pow(J[i][j][k], -1.0) *
                                 ((gconxx_px[i][j][k] + gconxy_py[i][j][k] + gconxz_pz[i][j][k]) * J[i][j][k] +
                                  gconxx[i][j][k] * J_px[i][j][k] + gconxy[i][j][k] * J_py[i][j][k] +
                                  gconxz[i][j][k] * J_pz[i][j][k]) *
                                 Va[i][j][k] +
                             (-2.0) * (gconxx[i][j][k] * Va_px[i][j][k] + gconxy[i][j][k] * Va_py[i][j][k] +
                                       gconxz[i][j][k] * Va_pz[i][j][k]));
                        h_Phi_pz_w[j][i][k] =
                            std::pow(Va[i][j][k], -3.0) *
                            (std::pow(J[i][j][k], -1.0) *
                                 ((gconxz_px[i][j][k] + gconyz_py[i][j][k] + gconzz_pz[i][j][k]) * J[i][j][k] +
                                  gconxz[i][j][k] * J_px[i][j][k] + gconyz[i][j][k] * J_py[i][j][k] +
                                  gconzz[i][j][k] * J_pz[i][j][k]) *
                                 Va[i][j][k] +
                             (-2.0) * (gconxz[i][j][k] * Va_px[i][j][k] + gconyz[i][j][k] * Va_py[i][j][k] +
                                       gconzz[i][j][k] * Va_pz[i][j][k]));
                        h_Phi_px2_w[j][i][k] = gconxx[i][j][k] * std::pow(Va[i][j][k], -2.0);
                        h_Phi_pxz_w[j][i][k] = 2.0 * gconxz[i][j][k] * std::pow(Va[i][j][k], -2.0);
                        h_Phi_pz2_w[j][i][k] = gconzz[i][j][k] * std::pow(Va[i][j][k], -2.0);
                        h_Phi2w[j][i][k * 5 + 0] = h_Phi_px_w[j][i][k];
                        h_Phi2w[j][i][k * 5 + 1] = h_Phi_pz_w[j][i][k];
                        h_Phi2w[j][i][k * 5 + 2] = h_Phi_px2_w[j][i][k];
                        h_Phi2w[j][i][k * 5 + 3] = h_Phi_pxz_w[j][i][k];
                        h_Phi2w[j][i][k * 5 + 4] = h_Phi_pz2_w[j][i][k];

                        // Perturbed Parallel Current

                        h_A_dJpB[j][i][k] =
                            std::pow(B[i][j][k], -3.0) *
                            (2.0 * B_py[i][j][k] * (B_px[i][j][k] * gconxy[i][j][k] + B_pz[i][j][k] * gconyz[i][j][k]) +
                             B[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                 ((B_px2[i][j][k] * gconxx[i][j][k] + 2.0 * B_pxz[i][j][k] * gconxz[i][j][k] +
                                   B_pz[i][j][k] * gconxz_px[i][j][k] +
                                   B_px[i][j][k] * (gconxx_px[i][j][k] + gconxy_py[i][j][k] + gconxz_pz[i][j][k]) +
                                   B_pz[i][j][k] * gconyz_py[i][j][k] + B_pz2[i][j][k] * gconzz[i][j][k] +
                                   B_pz[i][j][k] * gconzz_pz[i][j][k]) *
                                      J[i][j][k] +
                                  B_px[i][j][k] * gconxx[i][j][k] * J_px[i][j][k] +
                                  B_pz[i][j][k] * gconxz[i][j][k] * J_px[i][j][k] +
                                  B_px[i][j][k] * gconxy[i][j][k] * J_py[i][j][k] +
                                  B_pz[i][j][k] * gconyz[i][j][k] * J_py[i][j][k] +
                                  B_px[i][j][k] * gconxz[i][j][k] * J_pz[i][j][k] +
                                  B_pz[i][j][k] * gconzz[i][j][k] * J_pz[i][j][k]));
                        h_A_px_dJpB[j][i][k] =
                            (-1.0) * std::pow(B[i][j][k], -2.0) *
                            (2.0 * B_py[i][j][k] * gconxy[i][j][k] +
                             B[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                 ((gconxx_px[i][j][k] + gconxy_py[i][j][k] + gconxz_pz[i][j][k]) * J[i][j][k] +
                                  gconxx[i][j][k] * J_px[i][j][k] + gconxy[i][j][k] * J_py[i][j][k] +
                                  gconxz[i][j][k] * J_pz[i][j][k]));
                        h_A_pz_dJpB[j][i][k] =
                            (-1.0) * std::pow(B[i][j][k], -2.0) *
                            (2.0 * B_py[i][j][k] * gconyz[i][j][k] +
                             B[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                 ((gconxz_px[i][j][k] + gconyz_py[i][j][k] + gconzz_pz[i][j][k]) * J[i][j][k] +
                                  gconxz[i][j][k] * J_px[i][j][k] + gconyz[i][j][k] * J_py[i][j][k] +
                                  gconzz[i][j][k] * J_pz[i][j][k]));
                        h_A_px2_dJpB[j][i][k] = (-1.0) * std::pow(B[i][j][k], -1.0) * gconxx[i][j][k];
                        h_A_pxz_dJpB[j][i][k] = (-2.0) * std::pow(B[i][j][k], -1.0) * gconxz[i][j][k];
                        h_A_pz2_dJpB[j][i][k] = (-1.0) * std::pow(B[i][j][k], -1.0) * gconzz[i][j][k];
                        h_A2dJpB[j][i][k * 6 + 0] = h_A_dJpB[j][i][k];
                        h_A2dJpB[j][i][k * 6 + 1] = h_A_px_dJpB[j][i][k];
                        h_A2dJpB[j][i][k * 6 + 2] = h_A_pz_dJpB[j][i][k];
                        h_A2dJpB[j][i][k * 6 + 3] = h_A_px2_dJpB[j][i][k];
                        h_A2dJpB[j][i][k * 6 + 4] = h_A_pxz_dJpB[j][i][k];
                        h_A2dJpB[j][i][k * 6 + 5] = h_A_pz2_dJpB[j][i][k];

                        // Parallel Resistive

                        h_A_resistive[j][i][k] = h_A_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef + 1.0;
                        h_A_px_resistive[j][i][k] = h_A_px_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef;
                        h_A_pz_resistive[j][i][k] = h_A_pz_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef;
                        h_A_px2_resistive[j][i][k] = h_A_px2_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef;
                        h_A_pxz_resistive[j][i][k] = h_A_pxz_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef;
                        h_A_pz2_resistive[j][i][k] = h_A_pz2_dJpB[j][i][k] * B[i][j][k] * dt * nablaPerp2A.coef;

                        // Perpendicular Dissipation

                        h_F_perp2[j][i][k] = 1.0;
                        h_F_px_perp2[j][i][k] =
                            std::pow(J[i][j][k], -1.0) *
                            ((gconxx_px[i][j][k] + gconxy_py[i][j][k] + gconxz_pz[i][j][k]) * J[i][j][k] +
                             gconxx[i][j][k] * J_px[i][j][k] + gconxy[i][j][k] * J_py[i][j][k] +
                             gconxz[i][j][k] * J_pz[i][j][k]);
                        h_F_pz_perp2[j][i][k] =
                            std::pow(J[i][j][k], -1.0) *
                            ((gconxz_px[i][j][k] + gconyz_py[i][j][k] + gconzz_pz[i][j][k]) * J[i][j][k] +
                             gconxz[i][j][k] * J_px[i][j][k] + gconyz[i][j][k] * J_py[i][j][k] +
                             gconzz[i][j][k] * J_pz[i][j][k]);
                        h_F_px2_perp2[j][i][k] = gconxx[i][j][k];
                        h_F_pxz_perp2[j][i][k] = 2.0 * gconxz[i][j][k];
                        h_F_pz2_perp2[j][i][k] = gconzz[i][j][k];
                        h_F2perp2[j][i][k * 5 + 0] = h_F_px_perp2[j][i][k];
                        h_F2perp2[j][i][k * 5 + 1] = h_F_pz_perp2[j][i][k];
                        h_F2perp2[j][i][k * 5 + 2] = h_F_px2_perp2[j][i][k];
                        h_F2perp2[j][i][k * 5 + 3] = h_F_pxz_perp2[j][i][k];
                        h_F2perp2[j][i][k * 5 + 4] = h_F_pz2_perp2[j][i][k];

                        // Perturbed Parallel Vector Potential

                        h_Phi_A[j][i][k] = 0.0;
                        h_Phi_px_A[j][i][k] = 0.0;
                        h_Phi_py_A[j][i][k] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k];
                        h_Phi_pz_A[j][i][k] = 0.0;

                        h_dNe_A[j][i][k] = 0.0;
                        h_dNe_px_A[j][i][k] = 0.0;
                        h_dNe_py_A[j][i][k] = 1.0 / 2.0 * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                              std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_dNe_pz_A[j][i][k] = 0.0;

                        h_A_A[j][i][k] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Ne_px[i][j][k] * Te[i][j][k] *
                            std::pow(NormQE, -1.0);
                        h_A_px_A[j][i][k] = 0.0;
                        h_A_py_A[j][i][k] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] *
                                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Ne_px[i][j][k] *
                                            Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_A_pz_A[j][i][k] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] *
                                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Ne_px[i][j][k] *
                                            Te[i][j][k] * std::pow(NormQE, -1.0);

                        h_APhidNe2A[j][i][k * 5 + 0] = h_A_A[j][i][k];
                        h_APhidNe2A[j][i][k * 5 + 1] = h_A_py_A[j][i][k];
                        h_APhidNe2A[j][i][k * 5 + 2] = h_A_pz_A[j][i][k];
                        h_APhidNe2A[j][i][k * 5 + 3] = h_Phi_py_A[j][i][k];
                        h_APhidNe2A[j][i][k * 5 + 4] = h_dNe_py_A[j][i][k];

                        // Perturbed Density

                        h_Phi_dNe[j][i][k] = 0.0;
                        h_Phi_px_dNe[j][i][k] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-2.0) * B_pz[i][j][k] * gcovyy[i][j][k] + 2.0 * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * Ne[i][j][k];
                        h_Phi_py_dNe[j][i][k] =
                            std::pow(B[i][j][k], -3.0) * std::pow(J[i][j][k], -1.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k]) *
                                 Ne[i][j][k] +
                             Bny[i][j][k] *
                                 (2.0 * B_pz[i][j][k] * gcovxy[i][j][k] * Ne[i][j][k] +
                                  (-2.0) * B_px[i][j][k] * gcovyz[i][j][k] * Ne[i][j][k] +
                                  B[i][j][k] * (((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]) * Ne[i][j][k] +
                                                gcovyz[i][j][k] * Ne_px[i][j][k])));
                        h_Phi_pz_dNe[j][i][k] =
                            std::pow(B[i][j][k], -3.0) * std::pow(J[i][j][k], -1.0) *
                            (B[i][j][k] *
                                 (Bny_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyy[i][j][k]) *
                                 Ne[i][j][k] +
                             (-1.0) * Bny[i][j][k] *
                                 (2.0 * B_py[i][j][k] * gcovxy[i][j][k] * Ne[i][j][k] +
                                  (-2.0) * B_px[i][j][k] * gcovyy[i][j][k] * Ne[i][j][k] +
                                  B[i][j][k] * (((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) * Ne[i][j][k] +
                                                gcovyy[i][j][k] * Ne_px[i][j][k])));

                        h_dPe_dNe[j][i][k] = 0.0;
                        h_dPe_px_dNe[j][i][k] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 (2.0 * B_pz[i][j][k] * gcovyy[i][j][k] + (-2.0) * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_dPe_py_dNe[j][i][k] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-2.0) * B_pz[i][j][k] * gcovxy[i][j][k] + 2.0 * B_px[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_dPe_pz_dNe[j][i][k] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_py[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyy[i][j][k]) +
                             Bny[i][j][k] *
                                 (2.0 * B_py[i][j][k] * gcovxy[i][j][k] + (-2.0) * B_px[i][j][k] * gcovyy[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);

                        h_dJpB_dNe[j][i][k] = 0.0;
                        h_dJpB_px_dNe[j][i][k] = 0.0;
                        h_dJpB_py_dNe[j][i][k] = Bny[i][j][k] * std::pow(NormQE, -1.0);
                        h_dJpB_pz_dNe[j][i][k] = 0.0;

                        h_A_dNe[j][i][k] =
                            std::pow(B[i][j][k], -2.0) * std::pow(J[i][j][k], -1.0) *
                            (B[i][j][k] * (gcovyz[i][j][k] * (Bny_py[i][j][k] * JpB_px[i][j][k] +
                                                              (-1.0) * Bny_px[i][j][k] * JpB_py[i][j][k]) +
                                           gcovyy[i][j][k] * ((-1.0) * Bny_pz[i][j][k] * JpB_px[i][j][k] +
                                                              Bny_px[i][j][k] * JpB_pz[i][j][k]) +
                                           gcovxy[i][j][k] * (Bny_pz[i][j][k] * JpB_py[i][j][k] +
                                                              (-1.0) * Bny_py[i][j][k] * JpB_pz[i][j][k])) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] * JpB_px[i][j][k] +
                                  (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] * JpB_px[i][j][k] +
                                  B_px[i][j][k] * gcovyz[i][j][k] * JpB_py[i][j][k] +
                                  (-1.0) * B_px[i][j][k] * gcovyy[i][j][k] * JpB_pz[i][j][k] +
                                  gcovxy[i][j][k] *
                                      ((-1.0) * B_pz[i][j][k] * JpB_py[i][j][k] + B_py[i][j][k] * JpB_pz[i][j][k]) +
                                  B[i][j][k] *
                                      ((-1.0) * gcovyy_pz[i][j][k] * JpB_px[i][j][k] +
                                       gcovyz_py[i][j][k] * JpB_px[i][j][k] + gcovxy_pz[i][j][k] * JpB_py[i][j][k] +
                                       (-1.0) * gcovyz_px[i][j][k] * JpB_py[i][j][k] +
                                       ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) * JpB_pz[i][j][k]))) *
                            std::pow(NormQE, -1.0);
                        h_A_px_dNe[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            ((-1.0) * gcovyz[i][j][k] * JpB_py[i][j][k] + gcovyy[i][j][k] * JpB_pz[i][j][k]) *
                            std::pow(NormQE, -1.0);
                        h_A_py_dNe[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            (gcovyz[i][j][k] * JpB_px[i][j][k] + (-1.0) * gcovxy[i][j][k] * JpB_pz[i][j][k]) *
                            std::pow(NormQE, -1.0);
                        h_A_pz_dNe[j][i][k] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * std::pow(J[i][j][k], -1.0) *
                            ((-1.0) * gcovyy[i][j][k] * JpB_px[i][j][k] + gcovxy[i][j][k] * JpB_py[i][j][k]) *
                            std::pow(NormQE, -1.0);

                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 0] = h_dPe_px_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 1] = h_dPe_py_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 2] = h_dPe_pz_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 3] = h_Phi_px_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 4] = h_Phi_py_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 5] = h_Phi_pz_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 6] = h_A_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 7] = h_A_px_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 8] = h_A_py_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 9] = h_A_pz_dNe[j][i][k];
                        h_dPePhiAdJpB2dNe[j][i][k * 11 + 10] = h_dJpB_py_dNe[j][i][k];

                        // Perturbed Temperature

                        h_Phi_dTe[j][i][k] = 0.0;
                        h_Phi_px_dTe[j][i][k] = 0.0;
                        h_Phi_py_dTe[j][i][k] = std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] *
                                                std::pow(J[i][j][k], -1.0) * Te_px[i][j][k];
                        h_Phi_pz_dTe[j][i][k] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] *
                                                std::pow(J[i][j][k], -1.0) * Te_px[i][j][k];

                        h_dTe_dTe[j][i][k] = 0.0;
                        h_dTe_px_dTe[j][i][k] = 0.0;
                        h_dTe_py_dTe[j][i][k] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                std::pow(Ne[i][j][k], -1.0) * Ne_px[i][j][k] * Te[i][j][k] *
                                                std::pow(NormQE, -1.0);
                        h_dTe_pz_dTe[j][i][k] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                std::pow(Ne[i][j][k], -1.0) * Ne_px[i][j][k] * Te[i][j][k] *
                                                std::pow(NormQE, -1.0);

                        h_dNe_dTe[j][i][k] = 0.0;
                        h_dNe_px_dTe[j][i][k] = 0.0;
                        h_dNe_py_dTe[j][i][k] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * Te_px[i][j][k] *
                                                std::pow(NormQE, -1.0);
                        h_dNe_pz_dTe[j][i][k] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * Te_px[i][j][k] *
                                                std::pow(NormQE, -1.0);

                        h_PhidTedNe2dTe[j][i][k * 6 + 0] = h_Phi_py_dTe[j][i][k];
                        h_PhidTedNe2dTe[j][i][k * 6 + 1] = h_Phi_pz_dTe[j][i][k];
                        h_PhidTedNe2dTe[j][i][k * 6 + 2] = h_dTe_py_dTe[j][i][k];
                        h_PhidTedNe2dTe[j][i][k * 6 + 3] = h_dTe_pz_dTe[j][i][k];
                        h_PhidTedNe2dTe[j][i][k * 6 + 4] = h_dNe_py_dTe[j][i][k];
                        h_PhidTedNe2dTe[j][i][k * 6 + 5] = h_dNe_pz_dTe[j][i][k];

                        // Single Fluid Pressure

                        h_Phi_dP[j][i][k] = 0.0;
                        h_Phi_px_dP[j][i][k] =
                            2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] * (Bny_pz[i][j][k] * gcovyy[i][j][k] - Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovyy_pz[i][j][k] - gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * P[i][j][k] * Gamma;
                        h_Phi_py_dP[j][i][k] =
                            std::pow(B[i][j][k], -4.0) * std::pow(J[i][j][k], -1.0) *
                            (2.0 * B[i][j][k] * Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovxy[i][j][k] - B_px[i][j][k] * gcovyz[i][j][k]) * P[i][j][k] *
                                 Gamma +
                             2.0 * std::pow(Bny[i][j][k], 3.0) *
                                 (((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) * gcovyz[i][j][k] +
                                  gcovyy[i][j][k] * (gcovxy_pz[i][j][k] - gcovyz_px[i][j][k]) +
                                  gcovxy[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k])) *
                                 P[i][j][k] * Gamma +
                             std::pow(B[i][j][k], 2.0) *
                                 ((-2.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] * P[i][j][k] * Gamma +
                                  2.0 * Bny_px[i][j][k] * gcovyz[i][j][k] * P[i][j][k] * Gamma +
                                  Bny[i][j][k] *
                                      (gcovyz[i][j][k] * P_px[i][j][k] +
                                       2.0 * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]) * P[i][j][k] * Gamma)));
                        h_Phi_pz_dP[j][i][k] =
                            std::pow(B[i][j][k], -3.0) * std::pow(J[i][j][k], -1.0) *
                            (2.0 * B[i][j][k] *
                                 (Bny_py[i][j][k] * gcovxy[i][j][k] - Bny_px[i][j][k] * gcovyy[i][j][k]) * P[i][j][k] *
                                 Gamma -
                             Bny[i][j][k] * (2.0 * B_py[i][j][k] * gcovxy[i][j][k] * P[i][j][k] * Gamma -
                                             2.0 * B_px[i][j][k] * gcovyy[i][j][k] * P[i][j][k] * Gamma +
                                             B[i][j][k] * (gcovyy[i][j][k] * P_px[i][j][k] +
                                                           2.0 * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) *
                                                               P[i][j][k] * Gamma)));

                        h_Phi2dP[j][i][k * 3 + 0] = h_Phi_px_dP[j][i][k];
                        h_Phi2dP[j][i][k * 3 + 1] = h_Phi_py_dP[j][i][k];
                        h_Phi2dP[j][i][k * 3 + 2] = h_Phi_pz_dP[j][i][k];

                        // Equilibrium Density and Temperature

                        h_Ne0[j][i][k] = Ne[i][j][k];
                        h_Te0[j][i][k] = Te[i][j][k];
                        h_Ne0_px[j][i][k] = Ne_px[i][j][k];
                        h_Te0_px[j][i][k] = Te_px[i][j][k];
                    }
                }
            }

            /*-------------------------Nonlinear--------------------------*/

            for (int i = 0; i < gridNx; i++) {
                for (int j = 0; j < gridNy; j++) {
                    for (int k = 0; k < gridNz; k++) {

                        // Vorticity

                        h_wPhi_w[j][i][k * 6 + 0] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_wPhi_w[j][i][k * 6 + 1] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_wPhi_w[j][i][k * 6 + 2] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_wPhi_w[j][i][k * 6 + 3] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_wPhi_w[j][i][k * 6 + 4] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_wPhi_w[j][i][k * 6 + 5] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);

                        h_AdJpB_w[j][i][k * 9 + 0] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 1] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 2] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 (B_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyy[i][j][k]) +
                             B[i][j][k] *
                                 ((-1.0) * Bny_py[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyy[i][j][k] +
                                  Bny[i][j][k] * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 3] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                     gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 4] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 5] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 6] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                     gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 7] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                     gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_AdJpB_w[j][i][k * 9 + 8] =
                            std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);

                        // Perturbed Parallel Vector Potential

                        h_PhiA_A[j][i][k * 9 + 0] =
                            std::pow(B[i][j][k], -3.0) *
                            (Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 1] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 2] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 3] =
                            std::pow(B[i][j][k], -3.0) *
                            (Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 4] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 5] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 6] =
                            std::pow(B[i][j][k], -3.0) *
                            (Bny[i][j][k] *
                                 ((-1.0) * B_py[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyy[i][j][k]) +
                             B[i][j][k] *
                                 (Bny_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyy[i][j][k] +
                                  Bny[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 7] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                    gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiA_A[j][i][k * 9 + 8] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);

                        h_NeA_A[j][i][k * 9 + 0] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] *
                            std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 1] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 2] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 3] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] *
                            std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 4] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 5] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 6] =
                            1.0 / 2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_py[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyy[i][j][k]) +
                             Bny[i][j][k] *
                                 (B_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyy[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] *
                            std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 7] = 1.0 / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);
                        h_NeA_A[j][i][k * 9 + 8] = (-1.0) / 2.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                   gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                   std::pow(Ne[i][j][k], -1.0) * Te[i][j][k] * std::pow(NormQE, -1.0);

                        // Perturbed Density

                        h_AdJpB_dNe[j][i][k * 9 + 0] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] + Bny_py[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 1] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k]) +
                             B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 2] =
                            std::pow(B[i][j][k], -2.0) *
                            (Bny[i][j][k] *
                                 (B_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyy[i][j][k]) +
                             B[i][j][k] *
                                 ((-1.0) * Bny_py[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyy[i][j][k] +
                                  Bny[i][j][k] * ((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 3] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                       gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                       std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 4] = std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovyy[i][j][k] *
                                                       std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 5] = std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovyz[i][j][k] *
                                                       std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 6] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                       gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                       std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 7] = (-1.0) * std::pow(B[i][j][k], -1.0) * Bny[i][j][k] *
                                                       gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0) *
                                                       std::pow(NormQE, -1.0);
                        h_AdJpB_dNe[j][i][k * 9 + 8] = std::pow(B[i][j][k], -1.0) * Bny[i][j][k] * gcovxy[i][j][k] *
                                                       std::pow(J[i][j][k], -1.0) * std::pow(NormQE, -1.0);

                        h_dNePhi_dNe[j][i][k * 9 + 0] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 (Bny_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-2.0) * B_pz[i][j][k] * gcovyy[i][j][k] + 2.0 * B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 1] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 ((-1.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 (2.0 * B_pz[i][j][k] * gcovxy[i][j][k] + (-2.0) * B_px[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 2] =
                            std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] *
                                 (Bny_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyy[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-2.0) * B_py[i][j][k] * gcovxy[i][j][k] + 2.0 * B_px[i][j][k] * gcovyy[i][j][k] +
                                  B[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 3] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 4] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                        gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 5] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                        gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 6] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 7] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dNePhi_dNe[j][i][k * 9 + 8] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                        gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);

                        // Perturbed Temperature

                        h_PhiTe_dTe[j][i][k * 6 + 0] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                       gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiTe_dTe[j][i][k * 6 + 1] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiTe_dTe[j][i][k * 6 + 2] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiTe_dTe[j][i][k * 6 + 3] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                       gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiTe_dTe[j][i][k * 6 + 4] = (-1.0) * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                       gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_PhiTe_dTe[j][i][k * 6 + 5] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);

                        h_PhiTeA_dTe[j][i][k * 18 + 0] =
                            std::pow(B[i][j][k], -4.0) *
                            (gcovyz[i][j][k] *
                                 (Bny[i][j][k] *
                                      (B_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyz[i][j][k]) +
                                  B[i][j][k] *
                                      ((-1.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k] +
                                       Bny[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]))) +
                             gcovxz[i][j][k] *
                                 (Bny[i][j][k] *
                                      ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k]) +
                                  B[i][j][k] *
                                      (Bny_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k] +
                                       Bny[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) +
                             (Bny[i][j][k] *
                                  ((-1.0) * B_py[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyy[i][j][k]) +
                              B[i][j][k] *
                                  (Bny_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyy[i][j][k] +
                                   Bny[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]))) *
                                 gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 1] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (std::pow(gcovyz[i][j][k], 2.0) + (-1.0) * gcovyy[i][j][k] * gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 2] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * gcovxz[i][j][k] * gcovyz[i][j][k] + gcovxy[i][j][k] * gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 3] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (gcovxz[i][j][k] * gcovyy[i][j][k] + (-1.0) * gcovxy[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 4] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (((-1.0) * gcovxy_py[i][j][k] + gcovyy_px[i][j][k]) * gcovyz[i][j][k] +
                             gcovyy[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k]) +
                             gcovxy[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k])) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 5] =
                            (-1.0) * std::pow(B[i][j][k], -4.0) *
                            (gcovyz[i][j][k] *
                                 (Bny[i][j][k] *
                                      (B_pz[i][j][k] * gcovxy[i][j][k] + (-1.0) * B_px[i][j][k] * gcovyz[i][j][k]) +
                                  B[i][j][k] *
                                      ((-1.0) * Bny_pz[i][j][k] * gcovxy[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k] +
                                       Bny[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]))) +
                             gcovxz[i][j][k] *
                                 (Bny[i][j][k] *
                                      ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k]) +
                                  B[i][j][k] *
                                      (Bny_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k] +
                                       Bny[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k]))) +
                             (Bny[i][j][k] *
                                  ((-1.0) * B_py[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyy[i][j][k]) +
                              B[i][j][k] *
                                  (Bny_py[i][j][k] * gcovxy[i][j][k] + (-1.0) * Bny_px[i][j][k] * gcovyy[i][j][k] +
                                   Bny[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]))) *
                                 gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 6] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * std::pow(gcovyz[i][j][k], 2.0) + gcovyy[i][j][k] * gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 7] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (gcovxz[i][j][k] * gcovyz[i][j][k] + (-1.0) * gcovxy[i][j][k] * gcovzz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 8] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * gcovxz[i][j][k] * gcovyy[i][j][k] + gcovxy[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 9] =
                            std::pow(B[i][j][k], -4.0) *
                            (B[i][j][k] * ((-1.0) * Bny_pz[i][j][k] * std::pow(gcovxy[i][j][k], 2.0) +
                                           (-1.0) * Bny_px[i][j][k] * gcovxz[i][j][k] * gcovyy[i][j][k] +
                                           gcovxy[i][j][k] *
                                               (Bny_py[i][j][k] * gcovxz[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k]) +
                                           gcovxx[i][j][k] * (Bny_pz[i][j][k] * gcovyy[i][j][k] +
                                                              (-1.0) * Bny_py[i][j][k] * gcovyz[i][j][k])) +
                             Bny[i][j][k] *
                                 (B_pz[i][j][k] * std::pow(gcovxy[i][j][k], 2.0) +
                                  gcovxz[i][j][k] * (B_px[i][j][k] * gcovyy[i][j][k] +
                                                     B[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k])) +
                                  (-1.0) * gcovxy[i][j][k] *
                                      (B_py[i][j][k] * gcovxz[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k] +
                                       B[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k])) +
                                  gcovxx[i][j][k] *
                                      ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k] +
                                       B[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k])))) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 10] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * gcovxz[i][j][k] * gcovyy[i][j][k] + gcovxy[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 11] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (gcovxy[i][j][k] * gcovxz[i][j][k] + (-1.0) * gcovxx[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 12] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * std::pow(gcovxy[i][j][k], 2.0) + gcovxx[i][j][k] * gcovyy[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 13] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k]) * gcovyz[i][j][k] +
                             gcovyy[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]) +
                             gcovxy[i][j][k] * (gcovyy_pz[i][j][k] + (-1.0) * gcovyz_py[i][j][k])) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 14] =
                            std::pow(B[i][j][k], -4.0) *
                            (B[i][j][k] * (Bny_pz[i][j][k] * std::pow(gcovxy[i][j][k], 2.0) +
                                           Bny_px[i][j][k] * gcovxz[i][j][k] * gcovyy[i][j][k] +
                                           (-1.0) * gcovxy[i][j][k] *
                                               (Bny_py[i][j][k] * gcovxz[i][j][k] + Bny_px[i][j][k] * gcovyz[i][j][k]) +
                                           gcovxx[i][j][k] * ((-1.0) * Bny_pz[i][j][k] * gcovyy[i][j][k] +
                                                              Bny_py[i][j][k] * gcovyz[i][j][k])) +
                             Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * std::pow(gcovxy[i][j][k], 2.0) +
                                  (-1.0) * gcovxz[i][j][k] *
                                      (B_px[i][j][k] * gcovyy[i][j][k] +
                                       B[i][j][k] * (gcovxy_py[i][j][k] + (-1.0) * gcovyy_px[i][j][k])) +
                                  gcovxy[i][j][k] * (B_py[i][j][k] * gcovxz[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k] +
                                                     B[i][j][k] * (gcovxy_pz[i][j][k] + (-1.0) * gcovyz_px[i][j][k])) +
                                  gcovxx[i][j][k] *
                                      (B_pz[i][j][k] * gcovyy[i][j][k] + (-1.0) * B_py[i][j][k] * gcovyz[i][j][k] +
                                       B[i][j][k] * ((-1.0) * gcovyy_pz[i][j][k] + gcovyz_py[i][j][k])))) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 15] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (gcovxz[i][j][k] * gcovyy[i][j][k] + (-1.0) * gcovxy[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 16] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            ((-1.0) * gcovxy[i][j][k] * gcovxz[i][j][k] + gcovxx[i][j][k] * gcovyz[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);
                        h_PhiTeA_dTe[j][i][k * 18 + 17] =
                            std::pow(B[i][j][k], -3.0) * Bny[i][j][k] *
                            (std::pow(gcovxy[i][j][k], 2.0) + (-1.0) * gcovxx[i][j][k] * gcovyy[i][j][k]) *
                            std::pow(J[i][j][k], -2.0);

                        // Single Fluid Pressure

                        h_dPPhi_dP[j][i][k * 9 + 0] =
                            2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] * (Bny_pz[i][j][k] * gcovyy[i][j][k] - Bny_py[i][j][k] * gcovyz[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovyy[i][j][k] + B_py[i][j][k] * gcovyz[i][j][k] +
                                  B[i][j][k] * (gcovyy_pz[i][j][k] - gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * Gamma;
                        h_dPPhi_dP[j][i][k * 9 + 1] =
                            -2.0 * std::pow(B[i][j][k], -4.0) *
                            (B[i][j][k] * Bny[i][j][k] *
                                 ((-1.0) * B_pz[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyz[i][j][k]) +
                             std::pow(B[i][j][k], 2.0) *
                                 (Bny_pz[i][j][k] * gcovxy[i][j][k] - Bny_px[i][j][k] * gcovyz[i][j][k] +
                                  Bny[i][j][k] * (gcovxy_pz[i][j][k] - gcovyz_px[i][j][k])) +
                             std::pow(Bny[i][j][k], 3.0) *
                                 ((gcovxy_py[i][j][k] - gcovyy_px[i][j][k]) * gcovyz[i][j][k] +
                                  gcovyy[i][j][k] * ((-1.0) * gcovxy_pz[i][j][k] + gcovyz_px[i][j][k]) +
                                  gcovxy[i][j][k] * (gcovyy_pz[i][j][k] - gcovyz_py[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * Gamma;
                        h_dPPhi_dP[j][i][k * 9 + 2] =
                            2.0 * std::pow(B[i][j][k], -3.0) *
                            (B[i][j][k] * (Bny_py[i][j][k] * gcovxy[i][j][k] - Bny_px[i][j][k] * gcovyy[i][j][k]) +
                             Bny[i][j][k] *
                                 ((-1.0) * B_py[i][j][k] * gcovxy[i][j][k] + B_px[i][j][k] * gcovyy[i][j][k] +
                                  B[i][j][k] * (gcovxy_py[i][j][k] - gcovyy_px[i][j][k]))) *
                            std::pow(J[i][j][k], -1.0) * Gamma;
                        h_dPPhi_dP[j][i][k * 9 + 3] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dPPhi_dP[j][i][k * 9 + 4] = -1.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                      gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dPPhi_dP[j][i][k * 9 + 5] = -1.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                      gcovyz[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dPPhi_dP[j][i][k * 9 + 6] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dPPhi_dP[j][i][k * 9 + 7] =
                            std::pow(B[i][j][k], -2.0) * Bny[i][j][k] * gcovyy[i][j][k] * std::pow(J[i][j][k], -1.0);
                        h_dPPhi_dP[j][i][k * 9 + 8] = -1.0 * std::pow(B[i][j][k], -2.0) * Bny[i][j][k] *
                                                      gcovxy[i][j][k] * std::pow(J[i][j][k], -1.0);
                    }
                }
            }
        }

        if (hostId == 0) {
            logDone();
        }
    }
    template <int matrixType, typename innerDirichlet, typename outerDirichlet>
    void computeSparseMatrix() {

        constexpr const char* matrixName = matrixType == 0   ? "Poisson"
                                           : matrixType == 1 ? "Resistive"
                                           : matrixType == 2 ? "NablaPerp2Phi"
                                           : matrixType == 3 ? "NablaPerp2dNe"
                                           : matrixType == 4 ? "NablaPerp2dTe"
                                                             : "NablaPerp2dP";

        auto&& [csrR, csrC, csrV] = [&]() {
            if constexpr (matrixType == 0)
                return std::tie(d_laplacianCsrR, d_laplacianCsrC, d_laplacianCsrV);
            else if constexpr (matrixType == 1)
                return std::tie(d_resistiveCsrR, d_resistiveCsrC, d_resistiveCsrV);
            else if constexpr (matrixType == 2)
                return std::tie(d_PhiCsrR, d_PhiCsrC, d_PhiCsrV);
            else if constexpr (matrixType == 3)
                return std::tie(d_dNeCsrR, d_dNeCsrC, d_dNeCsrV);
            else if constexpr (matrixType == 4)
                return std::tie(d_dTeCsrR, d_dTeCsrC, d_dTeCsrV);
            else
                return std::tie(d_dPCsrR, d_dPCsrC, d_dPCsrV);
        }();

        auto&& [Configs, Datas, As, Xs, Bs] = [&]() {
            if constexpr (matrixType == 0)
                return std::tie(laplacianConfigs, laplacianDatas, laplacianAs, laplacianXs, laplacianBs);
            else if constexpr (matrixType == 1)
                return std::tie(resistiveConfigs, resistiveDatas, resistiveAs, resistiveXs, resistiveBs);
            else if constexpr (matrixType == 2)
                return std::tie(PhiConfigs, PhiDatas, PhiAs, PhiXs, PhiBs);
            else if constexpr (matrixType == 3)
                return std::tie(dNeConfigs, dNeDatas, dNeAs, dNeXs, dNeBs);
            else if constexpr (matrixType == 4)
                return std::tie(dTeConfigs, dTeDatas, dTeAs, dTeXs, dTeBs);
            else
                return std::tie(dPConfigs, dPDatas, dPAs, dPXs, dPBs);
        }();

        auto& xField = [&]() -> mhdReal**& {
            if constexpr (matrixType == 0)
                return d_Phi_midl;
            else if constexpr (matrixType == 1)
                return d_A_midr;
            else if constexpr (matrixType == 2)
                return d_Phi_midr;
            else if constexpr (matrixType == 3)
                return d_dNe_midr;
            else if constexpr (matrixType == 4)
                return d_dTe_midr;
            else
                return d_dPi_midr;
        }();
        auto& bField = [&]() -> mhdReal**& {
            if constexpr (matrixType == 0)
                return d_w_midl;
            else if constexpr (matrixType == 1)
                return d_A_midl;
            else if constexpr (matrixType == 2)
                return d_Phi_midl;
            else if constexpr (matrixType == 3)
                return d_dNe_midl;
            else if constexpr (matrixType == 4)
                return d_dTe_midl;
            else
                return d_dPi_midl;
        }();

        constexpr cudaDataType_t cusparseRealType = std::is_same_v<mhdReal, double> ? CUDA_R_64F : CUDA_R_32F;
        constexpr cudssDataType_t cudssRealType = std::is_same_v<mhdReal, double> ? CUDSS_R_64F : CUDSS_R_32F;

        auto logPhase = [&](const char* verb, const char* kind) {
            if (hostId == 0) {
                std::string msg = std::string(verb) + " " + matrixName + " " + kind + ".";
                logStart(msg.c_str());
            }
        };

        struct Coef {
            double cc, cx, cz, cx2, cxz, cz2;
        };

        auto loadCoefs = [&](int j, int i, int k) -> Coef {
            k = (NFP == 1) ? 0 : k;
            if constexpr (matrixType == 0) {
                return {0.0,
                        h_Phi_px_w[j][i][k],
                        h_Phi_pz_w[j][i][k],
                        h_Phi_px2_w[j][i][k],
                        h_Phi_pxz_w[j][i][k],
                        h_Phi_pz2_w[j][i][k]};
            } else if constexpr (matrixType == 1) {
                return {h_A_resistive[j][i][k],     h_A_px_resistive[j][i][k],  h_A_pz_resistive[j][i][k],
                        h_A_px2_resistive[j][i][k], h_A_pxz_resistive[j][i][k], h_A_pz2_resistive[j][i][k]};
            } else {
                double coef;
                if constexpr (matrixType == 2)
                    coef = nablaPerp2Phi.coef;
                else if constexpr (matrixType == 3)
                    coef = nablaPerp2dNe.coef;
                else if constexpr (matrixType == 4)
                    coef = nablaPerp2dTe.coef;
                else
                    coef = nablaPerp2dP.coef;
                return {h_F_perp2[j][i][k],
                        -h_F_px_perp2[j][i][k] * dt * coef,
                        -h_F_pz_perp2[j][i][k] * dt * coef,
                        -h_F_px2_perp2[j][i][k] * dt * coef,
                        -h_F_pxz_perp2[j][i][k] * dt * coef,
                        -h_F_pz2_perp2[j][i][k] * dt * coef};
            }
        };

        logPhase("Compute", "COO");

        matrix_i.clear();
        matrix_j.clear();
        matrix_v.clear();

        for (int j = hostId * hostNy; j < (hostId + 1) * hostNy; j++) {

            for (int i = 0; i < gridNx; i++) {
                for (int k = 0; k < gridNz; k++) {

                    int row_index = i * gridNz + k;

                    auto pushCoefs = [&](int i_offset, int k_offset, double value) {
                        int k_index = k + k_offset;
                        if (k_index < 0)
                            k_index += gridNz;
                        else if (k_index >= gridNz)
                            k_index -= gridNz;
                        matrix_i.emplace_back(row_index);
                        matrix_j.emplace_back((i + i_offset) * gridNz + k_index);
                        matrix_v.emplace_back(value);
                    };

                    if (i == 0) {

                        if constexpr (std::is_same_v<innerDirichlet, std::integral_constant<bool, true>>) {

                            pushCoefs(0, 0, 1.0);

                        } else {

                            const double coes[5] = {-25.0 / 12.0 / gridDx, 48.0 / 12.0 / gridDx, -36.0 / 12.0 / gridDx,
                                                    16.0 / 12.0 / gridDx, -3.0 / 12.0 / gridDx};
                            int idx = 0;
                            for (int i_offset = 0; i_offset <= 4; i_offset++) {
                                pushCoefs(i_offset, 0, coes[idx++]);
                            }
                        }

                    } else if (i == gridNx - 1) {

                        if constexpr (std::is_same_v<outerDirichlet, std::integral_constant<bool, true>>) {

                            pushCoefs(0, 0, 1.0);

                        } else {

                            const double coes[5] = {3.0 / 12.0 / gridDx, -16.0 / 12.0 / gridDx, 36.0 / 12.0 / gridDx,
                                                    -48.0 / 12.0 / gridDx, 25.0 / 12.0 / gridDx};
                            int idx = 0;
                            for (int i_offset = -4; i_offset <= 0; i_offset++) {
                                pushCoefs(i_offset, 0, coes[idx++]);
                            }
                        }

                    } else if (i == 1) {

                        auto [cc, cx, cz, cx2, cxz, cz2] = loadCoefs(j, i, k);
                        double coes[25];

                        coes[0] = (-1.0 / 48.0) * cxz / gridDx / gridDz;
                        coes[1] = (1.0 / 6.0) * cxz / gridDx / gridDz;
                        coes[2] = (1.0 / 12.0) * std::pow(gridDx, -2.0) * (11.0 * cx2 + (-3.0) * cx * gridDx);
                        coes[3] = (-1.0 / 6.0) * cxz / gridDx / gridDz;
                        coes[4] = (1.0 / 48.0) * cxz / gridDx / gridDz;

                        coes[5] = (-1.0 / 72.0) / gridDx * std::pow(gridDz, -2.0) *
                                  (6.0 * cz2 * gridDx + 5.0 * cxz * gridDz + (-6.0) * cz * gridDx * gridDz);
                        coes[6] = (1.0 / 9.0) / gridDx * std::pow(gridDz, -2.0) *
                                  (12.0 * cz2 * gridDx + 5.0 * cxz * gridDz + (-6.0) * cz * gridDx * gridDz);
                        coes[7] = (-5.0 / 6.0) * std::pow(gridDx, -2.0) * (2.0 * cx2 + cx * gridDx) +
                                  (-5.0 / 2.0) * cz2 * std::pow(gridDz, -2.0) + cc;
                        coes[8] = (1.0 / 9.0) / gridDx * std::pow(gridDz, -2.0) *
                                  (12.0 * cz2 * gridDx + (-5.0) * cxz * gridDz + 6.0 * cz * gridDx * gridDz);
                        coes[9] = (-1.0 / 72.0) / gridDx * std::pow(gridDz, -2.0) *
                                  (6.0 * cz2 * gridDx + (-5.0) * cxz * gridDz + 6.0 * cz * gridDx * gridDz);

                        coes[10] = (1.0 / 8.0) * cxz / gridDx / gridDz;
                        coes[11] = (-1.0) * cxz / gridDx / gridDz;
                        coes[12] = (1.0 / 2.0) * std::pow(gridDx, -2.0) * (cx2 + 3.0 * cx * gridDx);
                        coes[13] = cxz / gridDx / gridDz;
                        coes[14] = (-1.0 / 8.0) * cxz / gridDx / gridDz;

                        coes[15] = (-1.0 / 24.0) * cxz / gridDx / gridDz;
                        coes[16] = (1.0 / 3.0) * cxz / gridDx / gridDz;
                        coes[17] = (1.0 / 6.0) * std::pow(gridDx, -2.0) * (2.0 * cx2 + (-3.0) * cx * gridDx);
                        coes[18] = (-1.0 / 3.0) * cxz / gridDx / gridDz;
                        coes[19] = (1.0 / 24.0) * cxz / gridDx / gridDz;

                        coes[20] = (1.0 / 144.0) * cxz / gridDx / gridDz;
                        coes[21] = (-1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[22] = (-1.0 / 12.0) * std::pow(gridDx, -2.0) * (cx2 + (-1.0) * cx * gridDx);
                        coes[23] = (1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[24] = (-1.0 / 144.0) * cxz / gridDx / gridDz;

                        int idx = 0;
                        for (int i_offset = -1; i_offset <= 3; i_offset++) {
                            for (int k_offset = -2; k_offset <= 2; k_offset++) {
                                pushCoefs(i_offset, k_offset, coes[idx++]);
                            }
                        }

                    } else if (i == gridNx - 2) {

                        auto [cc, cx, cz, cx2, cxz, cz2] = loadCoefs(j, i, k);
                        double coes[25];

                        coes[0] = (-1.0 / 144.0) * cxz / gridDx / gridDz;
                        coes[1] = (1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[2] = (-1.0 / 12.0) * std::pow(gridDx, -2.0) * (cx2 + cx * gridDx);
                        coes[3] = (-1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[4] = (1.0 / 144.0) * cxz / gridDx / gridDz;

                        coes[5] = (1.0 / 24.0) * cxz / gridDx / gridDz;
                        coes[6] = (-1.0 / 3.0) * cxz / gridDx / gridDz;
                        coes[7] = (1.0 / 6.0) * std::pow(gridDx, -2.0) * (2.0 * cx2 + 3.0 * cx * gridDx);
                        coes[8] = (1.0 / 3.0) * cxz / gridDx / gridDz;
                        coes[9] = (-1.0 / 24.0) * cxz / gridDx / gridDz;

                        coes[10] = (-1.0 / 8.0) * cxz / gridDx / gridDz;
                        coes[11] = cxz / gridDx / gridDz;
                        coes[12] = (1.0 / 2.0) * std::pow(gridDx, -2.0) * (cx2 + (-3.0) * cx * gridDx);
                        coes[13] = (-1.0) * cxz / gridDx / gridDz;
                        coes[14] = (1.0 / 8.0) * cxz / gridDx / gridDz;

                        coes[15] = (1.0 / 72.0) / gridDx * std::pow(gridDz, -2.0) *
                                   ((-6.0) * cz2 * gridDx + 5.0 * cxz * gridDz + 6.0 * cz * gridDx * gridDz);
                        coes[16] = (1.0 / 9.0) / gridDx * std::pow(gridDz, -2.0) *
                                   (12.0 * cz2 * gridDx + (-5.0) * cxz * gridDz + (-6.0) * cz * gridDx * gridDz);
                        coes[17] = (5.0 / 6.0) * ((-2.0) * cx2 * std::pow(gridDx, -2.0) + cx / gridDx +
                                                  (-3.0) * cz2 * std::pow(gridDz, -2.0)) +
                                   cc;
                        coes[18] = (1.0 / 9.0) / gridDx * std::pow(gridDz, -2.0) *
                                   (12.0 * cz2 * gridDx + 5.0 * cxz * gridDz + 6.0 * cz * gridDx * gridDz);
                        coes[19] = (-1.0 / 72.0) / gridDx * std::pow(gridDz, -2.0) *
                                   (6.0 * cz2 * gridDx + 5.0 * cxz * gridDz + 6.0 * cz * gridDx * gridDz);

                        coes[20] = (1.0 / 48.0) * cxz / gridDx / gridDz;
                        coes[21] = (-1.0 / 6.0) * cxz / gridDx / gridDz;
                        coes[22] = (1.0 / 12.0) * std::pow(gridDx, -2.0) * (11.0 * cx2 + 3.0 * cx * gridDx);
                        coes[23] = (1.0 / 6.0) * cxz / gridDx / gridDz;
                        coes[24] = (-1.0 / 48.0) * cxz / gridDx / gridDz;

                        int idx = 0;
                        for (int i_offset = -3; i_offset <= 1; i_offset++) {
                            for (int k_offset = -2; k_offset <= 2; k_offset++) {
                                pushCoefs(i_offset, k_offset, coes[idx++]);
                            }
                        }

                    } else {

                        auto [cc, cx, cz, cx2, cxz, cz2] = loadCoefs(j, i, k);
                        double coes[25];

                        coes[0] = (1.0 / 144.0) * cxz / gridDx / gridDz;
                        coes[1] = (-1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[2] = (-1.0 / 12.0) * std::pow(gridDx, -2.0) * (cx2 + (-1.0) * cx * gridDx);
                        coes[3] = (1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[4] = (-1.0 / 144.0) * cxz / gridDx / gridDz;

                        coes[5] = (-1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[6] = (4.0 / 9.0) * cxz / gridDx / gridDz;
                        coes[7] = (1.0 / 3.0) * std::pow(gridDx, -2.0) * (4.0 * cx2 + (-2.0) * cx * gridDx);
                        coes[8] = (-4.0 / 9.0) * cxz / gridDx / gridDz;
                        coes[9] = (1.0 / 18.0) * cxz / gridDx / gridDz;

                        coes[10] = (-1.0 / 12.0) * std::pow(gridDz, -2.0) * (cz2 + (-1.0) * cz * gridDz);
                        coes[11] = (1.0 / 3.0) * std::pow(gridDz, -2.0) * (4.0 * cz2 + (-2.0) * cz * gridDz);
                        coes[12] = (-5.0 / 2.0) * cx2 * std::pow(gridDx, -2.0) +
                                   (-5.0 / 2.0) * cz2 * std::pow(gridDz, -2.0) + cc;
                        coes[13] = (2.0 / 3.0) * std::pow(gridDz, -2.0) * (2.0 * cz2 + cz * gridDz);
                        coes[14] = (-1.0 / 12.0) * std::pow(gridDz, -2.0) * (cz2 + cz * gridDz);

                        coes[15] = (1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[16] = (-4.0 / 9.0) * cxz / gridDx / gridDz;
                        coes[17] = (2.0 / 3.0) * std::pow(gridDx, -2.0) * (2.0 * cx2 + cx * gridDx);
                        coes[18] = (4.0 / 9.0) * cxz / gridDx / gridDz;
                        coes[19] = (-1.0 / 18.0) * cxz / gridDx / gridDz;

                        coes[20] = (-1.0 / 144.0) * cxz / gridDx / gridDz;
                        coes[21] = (1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[22] = (-1.0 / 12.0) * std::pow(gridDx, -2.0) * (cx2 + cx * gridDx);
                        coes[23] = (-1.0 / 18.0) * cxz / gridDx / gridDz;
                        coes[24] = (1.0 / 144.0) * cxz / gridDx / gridDz;

                        int idx = 0;
                        for (int i_offset = -2; i_offset <= 2; i_offset++) {
                            for (int k_offset = -2; k_offset <= 2; k_offset++) {
                                pushCoefs(i_offset, k_offset, coes[idx++]);
                            }
                        }
                    }
                }
            }
        }

        if (hostId == 0) {
            logDone();
        }

        int nnz = matrix_i.size() / hostNy;

        logPhase("Compute", "CSR");

        if (hostId == 0) {
            std::cout << "nnz * hostNy: " << matrix_i.size() << "." << std::endl;
            std::cout << "nnz: " << nnz << "." << std::endl;
        }

        Allocator DeviceAllocator;
        int** d_matrixCooR;
        mhdReal** d_matrixTempV;

        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * nnz, d_matrixCooR);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * nnz, d_matrixTempV);

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUDACHECK(cudaMemcpy(d_matrixCooR[i], matrix_i.data() + i * devNy * nnz, sizeof(int) * devNy * nnz,
                                 cudaMemcpyHostToDevice));
            CUDACHECK(cudaMemcpy(d_matrixTempV[i], matrix_v.data() + i * devNy * nnz, sizeof(mhdReal) * devNy * nnz,
                                 cudaMemcpyHostToDevice));
        }

        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * (gridNxz + 1), csrR);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * nnz, csrC);
        DeviceAllocator.allocateDeviceArrays(localId, devNums, devNy * nnz, csrV);

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUDACHECK(cudaMemcpy(csrC[i], matrix_j.data() + i * devNy * nnz, sizeof(int) * devNy * nnz,
                                 cudaMemcpyHostToDevice));
            CUDACHECK(cudaMemcpy(csrV[i], matrix_v.data() + i * devNy * nnz, sizeof(mhdReal) * devNy * nnz,
                                 cudaMemcpyHostToDevice));
        }

        std::vector<cusparseHandle_t> cusparseHandles(devNums);
        std::vector<std::vector<size_t>> pBufferSize(devNums, std::vector<size_t>(devNy));
        std::vector<std::vector<void*>> pBuffer(devNums, std::vector<void*>(devNy));
        std::vector<std::vector<int*>> permutation(devNums, std::vector<int*>(devNy));
        std::vector<std::vector<cusparseMatDescr_t>> descr(devNums, std::vector<cusparseMatDescr_t>(devNy));
        std::vector<std::vector<cusparseSpVecDescr_t>> sortedSpVec(devNums, std::vector<cusparseSpVecDescr_t>(devNy));
        std::vector<std::vector<cusparseDnVecDescr_t>> unsortedDnVec(devNums, std::vector<cusparseDnVecDescr_t>(devNy));

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUSPARSECHECK(cusparseCreate(&cusparseHandles[i]));

            for (int j = 0; j < devNy; j++) {

                CUSPARSECHECK(cusparseXcoo2csr(cusparseHandles[i], d_matrixCooR[i] + j * nnz, nnz, gridNxz,
                                               csrR[i] + j * (gridNxz + 1), CUSPARSE_INDEX_BASE_ZERO));
                CUSPARSECHECK(cusparseXcsrsort_bufferSizeExt(cusparseHandles[i], gridNxz, gridNxz, nnz,
                                                             csrR[i] + j * (gridNxz + 1), csrC[i] + j * nnz,
                                                             &pBufferSize[i][j]));
                CUDACHECK(cudaMalloc(&pBuffer[i][j], sizeof(char) * pBufferSize[i][j]));
                CUDACHECK(cudaMalloc(reinterpret_cast<void**>(&permutation[i][j]), sizeof(int) * nnz));
                CUSPARSECHECK(cusparseCreateIdentityPermutation(cusparseHandles[i], nnz, permutation[i][j]));
                CUSPARSECHECK(cusparseCreateMatDescr(&descr[i][j]));
                CUSPARSECHECK(cusparseXcsrsort(cusparseHandles[i], gridNxz, gridNxz, nnz, descr[i][j],
                                               csrR[i] + j * (gridNxz + 1), csrC[i] + j * nnz, permutation[i][j],
                                               pBuffer[i][j]));
                CUSPARSECHECK(cusparseCreateSpVec(&sortedSpVec[i][j], nnz, nnz, permutation[i][j], csrV[i] + j * nnz,
                                                  CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, cusparseRealType));
                CUSPARSECHECK(
                    cusparseCreateDnVec(&unsortedDnVec[i][j], nnz, d_matrixTempV[i] + j * nnz, cusparseRealType));
                CUSPARSECHECK(cusparseGather(cusparseHandles[i], unsortedDnVec[i][j], sortedSpVec[i][j]));
            }
        }

        DeviceAllocator.releaseDeviceArrays(localId, devNums, d_matrixCooR, d_matrixTempV);

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));
            CUSPARSECHECK(cusparseDestroy(cusparseHandles[i]));

            for (int j = 0; j < devNy; j++) {

                CUDACHECK(cudaFree(pBuffer[i][j]));
                CUDACHECK(cudaFree(permutation[i][j]));
                CUSPARSECHECK(cusparseDestroyMatDescr(descr[i][j]));
                CUSPARSECHECK(cusparseDestroySpVec(sortedSpVec[i][j]));
                CUSPARSECHECK(cusparseDestroyDnVec(unsortedDnVec[i][j]));
            }
        }

        if (hostId == 0) {
            logDone();
        }

        logPhase("Factorize", "CSR");

        if constexpr (matrixType == 0) {
            cudaStreams.resize(devNums, std::vector<cudaStream_t>(devNy));
            cudssHandles.resize(devNums, std::vector<cudssHandle_t>(devNy));
        }
        Configs.resize(devNums, std::vector<cudssConfig_t>(devNy));
        Datas.resize(devNums, std::vector<cudssData_t>(devNy));
        As.resize(devNums, std::vector<cudssMatrix_t>(devNy));
        Xs.resize(devNums, std::vector<cudssMatrix_t>(devNy));
        Bs.resize(devNums, std::vector<cudssMatrix_t>(devNy));

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));

            for (int j = 0; j < devNy; j++) {

                if constexpr (matrixType == 0) {
                    CUDACHECK(cudaStreamCreate(&cudaStreams[i][j]));
                    CUDSSCHECK(cudssCreate(&cudssHandles[i][j]));
                    CUDSSCHECK(cudssSetStream(cudssHandles[i][j], cudaStreams[i][j]));
                }
                CUDSSCHECK(cudssConfigCreate(&Configs[i][j]));
                CUDSSCHECK(cudssDataCreate(cudssHandles[i][j], &Datas[i][j]));

                cudssMatrixType_t mtype = CUDSS_MTYPE_GENERAL;
                cudssMatrixViewType_t mview = CUDSS_MVIEW_FULL;
                cudssIndexBase_t base = CUDSS_BASE_ZERO;

                int64_t nrows = gridNxz;
                int64_t ncols = gridNxz;
                int64_t ld = gridNxz;
                int64_t nrhs = 1;

                CUDSSCHECK(cudssMatrixCreateCsr(&As[i][j], nrows, ncols, nnz, csrR[i] + j * (gridNxz + 1), NULL,
                                                csrC[i] + j * nnz, csrV[i] + j * nnz, CUDSS_R_32I, CUDSS_R_32I,
                                                cudssRealType, mtype, mview, base));
                CUDSSCHECK(cudssMatrixCreateDn(&Xs[i][j], nrows, nrhs, ld, xField[i] + (j + gridGhost) * gridNxz,
                                               cudssRealType, CUDSS_LAYOUT_COL_MAJOR));
                CUDSSCHECK(cudssMatrixCreateDn(&Bs[i][j], nrows, nrhs, ld, bField[i] + (j + gridGhost) * gridNxz,
                                               cudssRealType, CUDSS_LAYOUT_COL_MAJOR));

                CUDSSCHECK(cudssExecute(cudssHandles[i][j], CUDSS_PHASE_ANALYSIS, Configs[i][j], Datas[i][j], As[i][j],
                                        Xs[i][j], Bs[i][j]));

                CUDSSCHECK(cudssExecute(cudssHandles[i][j], CUDSS_PHASE_FACTORIZATION, Configs[i][j], Datas[i][j],
                                        As[i][j], Xs[i][j], Bs[i][j]));
            }
        }

        if (hostId == 0) {
            size_t avail, total, used;
            CUDACHECK(cudaSetDevice(localId * devNums));
            CUDACHECK(cudaMemGetInfo(&avail, &total));
            used = total - avail;
            std::cout << BOLDYELLOW << "Device memory used: " << (double)used / 1024 / 1024 / 1024 << " GB." << RESET
                      << std::endl;
        }

        if (hostId == 0) {
            logDone();
        }
    }

    template <int picType, int disType, int spaceType, int velocityType>
    void loadParticles() {

        if (hostId == 0) {

            const char* label;
            if constexpr (picType == 0)
                label = "thermal ions";
            else if constexpr (picType == 1)
                label = "alpha particles";
            else if constexpr (picType == 2)
                label = "beam particles";

            std::cout << BOLDYELLOW << "Start: Load " << label;
            if constexpr (disType == 0)
                std::cout << BOLDYELLOW << " by Maxwell distribution." << RESET << std::endl;
            else if constexpr (disType == 1)
                std::cout << BOLDYELLOW << " by isotropic slowing-down distribution without erf function." << RESET
                          << std::endl;
            else if constexpr (disType == 2)
                std::cout << BOLDYELLOW << " by isotropic slowing-down distribution with erf function." << RESET
                          << std::endl;
            else if constexpr (disType == 3)
                std::cout << BOLDYELLOW << " by anisotropic slowing-down distribution without erf function." << RESET
                          << std::endl;
            else if constexpr (disType == 4)
                std::cout << BOLDYELLOW << " by anisotropic slowing-down distribution with erf function." << RESET
                          << std::endl;
        }

        double Jmax, Jvmax;
        double Mass, Vmin, Vmax, Vb, DeltaV, Lambda0, DeltaLambda2;

        std::vector<Rand01> xrand(devNums);
        std::vector<Rand01> yrand(devNums);
        std::vector<Rand01> zrand(devNums);
        std::vector<Rand01> Jrand(devNums);

        std::vector<Rand01> vrand(devNums);
        std::vector<Rand01> vprand(devNums);
        std::vector<Rand01> Jvrand(devNums);

        std::vector<RandNormal> vparand(devNums);
        std::vector<Rand01> vperand(devNums);

        using tempField = std::vector<std::vector<std::vector<double>>>;

        tempField tempJ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempB(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempN(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempT(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));

        if constexpr (picType == 0) {

            Mass = IonMass;
            Vmin = IonVmin;
            Vmax = IonVmax;
            Vb = IonVb;
            DeltaV = IonDeltaV;
            Lambda0 = IonLambda0;
            DeltaLambda2 = IonDeltaLambda2;

        } else if constexpr (picType == 1) {

            Mass = AlphaMass;
            Vmin = AlphaVmin;
            Vmax = AlphaVmax;
            Vb = AlphaVb;
            DeltaV = AlphaDeltaV;
            Lambda0 = AlphaLambda0;
            DeltaLambda2 = AlphaDeltaLambda2;

        } else if constexpr (picType == 2) {

            Mass = BeamMass;
            Vmin = BeamVmin;
            Vmax = BeamVmax;
            Vb = BeamVb;
            DeltaV = BeamDeltaV;
            Lambda0 = BeamLambda0;
            DeltaLambda2 = BeamDeltaLambda2;
        }

        int** picKeys;
        picReal** picValues;

        if constexpr (picType == 0) {
            picKeys = h_Ion_keys;
            picValues = h_Ion_values;
        } else if constexpr (picType == 1) {
            picKeys = h_Alpha_keys;
            picValues = h_Alpha_values;
        } else if constexpr (picType == 2) {
            picKeys = h_Beam_keys;
            picValues = h_Beam_values;
        }

        Jmax = 0.0;
        Jvmax = std::pow(Vmax, 2.0);

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempJ[i][j + 1][k + 1] = J[i][j][equilK];
                    tempB[i][j + 1][k + 1] = B[i][j][equilK];

                    if constexpr (picType == 0) {
                        tempN[i][j + 1][k + 1] = Ni[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ti[i][j][equilK];
                    } else if constexpr (picType == 1) {
                        tempN[i][j + 1][k + 1] = Na[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ta[i][j][equilK];
                    } else if constexpr (picType == 2) {
                        tempN[i][j + 1][k + 1] = Nb[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Tb[i][j][equilK];
                    }

                    if constexpr (spaceType == 0) {
                        if (tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1];
                    } else if constexpr (spaceType == 1) {
                        if (tempJ[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1];
                    }
                }
            }
        }

        auto fillTempGhost = [&](tempField& field) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 1; k <= gridNz; k++) {
                    field[i][0][k] = field[i][gridNy][k];
                    field[i][gridNy + 1][k] = field[i][1][k];
                }

                for (int j = 0; j < gridNy + 2; j++) {
                    field[i][j][0] = field[i][j][gridNz];
                    field[i][j][gridNz + 1] = field[i][j][1];
                }
            }
        };

        fillTempGhost(tempJ);
        fillTempGhost(tempB);
        fillTempGhost(tempN);
        fillTempGhost(tempT);

        auto interp3d = [&](const tempField& field, double x, double y, double z) {
            double li = (x - x0) / gridDx;
            double lj = (y - y0 + 0.5 * gridDy) / gridDy;
            double lk = (z - z0 + 0.5 * gridDz) / gridDz;
            int i = std::floor(li);
            int j = std::floor(lj);
            int k = std::floor(lk);
            double dx = li - i;
            double dy = lj - j;
            double dz = lk - k;

            double coes[8] = {};
            double cx[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
            double sx[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
            double cy[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
            double sy[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
            double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
            double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

            double result = 0.0;

            for (int index = 0; index < 8; index++)
                coes[index] =
                    (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

            result = field[i][j][k] * coes[0] + field[i][j + 1][k] * coes[1] + field[i + 1][j][k] * coes[2] +
                     field[i + 1][j + 1][k] * coes[3] + field[i][j][k + 1] * coes[4] +
                     field[i][j + 1][k + 1] * coes[5] + field[i + 1][j][k + 1] * coes[6] +
                     field[i + 1][j + 1][k + 1] * coes[7];

            return result;
        };

        const int repeatNz = (NFP == 1) ? gridNz : 1;
        const int picLoad = picDev / repeatNz;

#pragma omp parallel for num_threads(devNums)
        for (int devId = 0; devId < devNums; devId++) {
            for (int picId = 0; picId < picLoad; picId++) {

                int i, j, k;
                double li, lj, lk;
                double J, B, v, Jv, N, T, Lambda;
                double x, y, z, vp, mu, pw;

                if constexpr (spaceType == 0) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        N = interp3d(tempN, x, y, z);
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= N * J / Jmax);
                } else if constexpr (spaceType == 1) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= J / Jmax);
                }

                B = interp3d(tempB, x, y, z);
                N = interp3d(tempN, x, y, z);
                T = interp3d(tempT, x, y, z);

                if constexpr (velocityType == 0) {

                    if constexpr (disType == 0) {

                        double vth = std::sqrt(T * KEV / (Mass * MP * std::pow(VA0, 2.0)));
                        double vpara, vperp;

                        do {
                            vpara = vth * vparand[devId]();
                            vperp = vth * std::sqrt(-2.0 * std::log(1.0 - vperand[devId]()));
                            if constexpr (picType == 2)
                                vpara = std::fabs(vpara);
                            v = std::sqrt(std::pow(vpara, 2.0) + std::pow(vperp, 2.0));
                        } while (v <= Vmin || v >= Vmax);

                        vp = vpara;
                        mu = 0.5 * Mass * std::pow(vperp, 2.0) / B;
                        Lambda = mu / (0.5 * Mass * std::pow(v, 2.0));

                    } else if constexpr (disType == 1) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 2) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 3) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (Jvrand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 4) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (vperand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;
                    }

                    pw = N;

                } else if constexpr (velocityType == 1) {

                    do {
                        v = Vmax * vrand[devId]();
                        Jv = std::pow(v, 2.0);
                    } while (v <= Vmin || Jvrand[devId]() >= Jv / Jvmax);

                    if constexpr (picType == 2)
                        Lambda = vprand[devId]();
                    else
                        Lambda = 2.0 * vprand[devId]() - 1.0;
                    vp = v * Lambda;
                    mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(Lambda, 2.0)) / B;
                    Lambda = mu / (0.5 * Mass * std::pow(v, 2.0));

                    if constexpr (disType == 0)
                        pw = N * std::pow(T, -1.5) *
                             std::exp(-0.5 * Mass * std::pow(v, 2.0) * MP * std::pow(VA0, 2.0) / (T * KEV));
                    else if constexpr (disType == 1)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0));
                    else if constexpr (disType == 2)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) * (1.0 + std::erf((Vb - v) / DeltaV));
                    else if constexpr (disType == 3)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2);
                    else if constexpr (disType == 4)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2) *
                             (1.0 + std::erf((Vb - v) / DeltaV));
                }

                if constexpr (spaceType == 0)
                    pw /= N;
                else if constexpr (spaceType == 1)
                    pw *= 1.0;

                li = (x - x0PlusGhost) / gridDx;
                lj = (y - y0PlusGhost) / gridDy;
                lk = (z - z0PlusGhost) / gridDz;

                i = std::floor(li);
                j = std::floor(lj);
                k = std::floor(lk);

                for (int repeatId = 0; repeatId < repeatNz; repeatId++) {

                    const int picIndex = picId + picLoad * repeatId;
                    const int kIndex = k + repeatId;
                    const double zValue = z + repeatId * gridDz;

                    picKeys[devId][picIndex] = j * cellNxz + i * cellNz + kIndex;

                    picValues[devId][picIndex + 0 * picDev] = 0.999999 * x;
                    picValues[devId][picIndex + 1 * picDev] = y;
                    picValues[devId][picIndex + 2 * picDev] = zValue;
                    picValues[devId][picIndex + 3 * picDev] = vp;
                    picValues[devId][picIndex + 4 * picDev] = 0.0;
                    picValues[devId][picIndex + 5 * picDev] = pw;
                    picValues[devId][picIndex + 6 * picDev] = mu;
                }
            }
        }
#pragma omp barrier

        if (hostId == 0) {

            logDone();
        }
    }
    void loadParticles(std::string file) {

        logStart("Load particles from PICContinue file.");

        const size_t keysBytes = sizeof(int) * (size_t)devNums * picDev;
        const size_t valuesBytes = sizeof(picReal) * (size_t)devNums * picDev * 7;
        const size_t speciesSize = sizeof(picReal) + keysBytes + valuesBytes;
        const int enabledCount = (ifIon ? 1 : 0) + (ifAlpha ? 1 : 0) + (ifBeam ? 1 : 0);
        const size_t rankSize = enabledCount * speciesSize;

        std::ifstream input(file, std::ios::in | std::ios::binary);

        auto readBytes = [&](size_t offset, void* data, size_t bytes) {
            constexpr size_t chunkBytes = 1ULL << 30;
            char* ptr = reinterpret_cast<char*>(data);

            input.seekg(offset, std::ios::beg);

            for (size_t done = 0; done < bytes;) {
                const size_t chunk = (bytes - done > chunkBytes) ? chunkBytes : bytes - done;
                input.read(ptr + done, chunk);
                done += chunk;
            }
        };

        size_t cursor = (size_t)hostId * rankSize;

        auto readSection = [&](picReal& picConst, int** picKeys, picReal** picValues) {
            readBytes(cursor, &picConst, sizeof(picReal));
            readBytes(cursor + sizeof(picReal), picKeys[0], keysBytes);
            readBytes(cursor + sizeof(picReal) + keysBytes, picValues[0], valuesBytes);
            cursor += speciesSize;
        };

        if (ifIon)
            readSection(IonConst, h_Ion_keys, h_Ion_values);
        if (ifAlpha)
            readSection(AlphaConst, h_Alpha_keys, h_Alpha_values);
        if (ifBeam)
            readSection(BeamConst, h_Beam_keys, h_Beam_values);

        input.close();

        if (hostId == 0) {
            logDone();
        }
    }
    template <int picType>
    void computePhaseSpaceRange() {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute phase space range of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute phase space range of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute phase space range of beam particles.");
        }

        picReal* range;
        double Mass, Char, Vmin, Vmax;

        if constexpr (picType == 0) {
            range = IonEPphiLambda;
            Mass = IonMass;
            Char = IonChar;
            Vmin = IonVmin;
            Vmax = IonVmax;
        } else if constexpr (picType == 1) {
            range = AlphaEPphiLambda;
            Mass = AlphaMass;
            Char = AlphaChar;
            Vmin = AlphaVmin;
            Vmax = AlphaVmax;
        } else if constexpr (picType == 2) {
            range = BeamEPphiLambda;
            Mass = BeamMass;
            Char = BeamChar;
            Vmin = BeamVmin;
            Vmax = BeamVmax;
        }

        const double drho = RHO1 - RHO0;
        const double psitmax = PSITMAX / (B0 * L0 * L0);
        const double cm = VA0 / (L0 * (QE * B0 / MP));

        double minE = 0.5 * Mass * std::pow(Vmin, 2.0);
        double maxE = 0.5 * Mass * std::pow(Vmax, 2.0);

        double minPphi = std::numeric_limits<double>::infinity();
        double maxPphi = -std::numeric_limits<double>::infinity();
        double minLambda = 0.0;
        double maxLambda = 0.0;

        double minVpara = -Vmax;
        double maxVpara = Vmax;

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < equilNz; k++) {

                    double tempPphi, tempLambda;
                    double tempQ, tempPsip, tempJ, tempB, tempSFAcov;

                    tempQ = q[i][j][k];
                    tempPsip = psip[i][j][k];
                    tempJ = J[i][j][k];
                    tempB = B[i][j][k];

                    tempLambda = 1.0 / tempB;
                    if (tempLambda > maxLambda)
                        maxLambda = tempLambda;

                    if (NFP == 1)
                        tempSFAcov = SFAcovyz[i][j + gridGhost][k];
                    else
                        tempSFAcov = SFAcovyz[i][j + gridGhost][k] + tempQ * SFAcovzz[i][j + gridGhost][k];

                    tempPphi = cm * Mass * minVpara * 2 * psitmax * drho * (RHO0 + i * gridDx * drho) * tempSFAcov /
                                   (tempQ * tempJ * tempB) -
                               Char * tempPsip;
                    if (tempPphi < minPphi)
                        minPphi = tempPphi;
                    if (tempPphi > maxPphi)
                        maxPphi = tempPphi;

                    tempPphi = cm * Mass * maxVpara * 2 * psitmax * drho * (RHO0 + i * gridDx * drho) * tempSFAcov /
                                   (tempQ * tempJ * tempB) -
                               Char * tempPsip;
                    if (tempPphi < minPphi)
                        minPphi = tempPphi;
                    if (tempPphi > maxPphi)
                        maxPphi = tempPphi;
                }
            }
        }

        range[0] = (picReal)minE;
        range[1] = (picReal)maxE;
        range[2] = (picReal)minPphi;
        range[3] = (picReal)maxPphi;
        range[4] = (picReal)minLambda;
        range[5] = (picReal)maxLambda;

        if (hostId == 0) {

            if constexpr (picType == 0)
                std::cout << BOLDYELLOW << "Ion range: ";
            else if constexpr (picType == 1)
                std::cout << BOLDYELLOW << "Alpha range: ";
            else if constexpr (picType == 2)
                std::cout << BOLDYELLOW << "Beam range: ";

            std::cout << std::setprecision(std::numeric_limits<picReal>::digits10) << "E=[" << range[0] << ", "
                      << range[1] << "], "
                      << "Pphi=[" << range[2] << ", " << range[3] << "], "
                      << "Lambda=[" << range[4] << ", " << range[5] << "]." << RESET << std::endl;

            logDone();
        }
    }
    template <int picType>
    void computeEquilibriumPressure(std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute equilibrium pressure contributed by thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute equilibrium pressure contributed by alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute equilibrium pressure contributed by beam particles.");
        }

        picReal* picConst;
        int** picKeys;
        picReal** picValues;
        picReal Beta;
        size_t intraRankOffset;

        const size_t keysBytes = sizeof(int) * (size_t)devNums * picDev;
        const size_t valuesBytes = sizeof(picReal) * (size_t)devNums * picDev * 7;
        const size_t speciesSize = sizeof(picReal) + keysBytes + valuesBytes;

        if constexpr (picType == 0) {
            picConst = &IonConst;
            picKeys = h_Ion_keys;
            picValues = h_Ion_values;
            Beta = IonBeta;
            intraRankOffset = 0;
        } else if constexpr (picType == 1) {
            picConst = &AlphaConst;
            picKeys = h_Alpha_keys;
            picValues = h_Alpha_values;
            Beta = AlphaBeta;
            intraRankOffset = ifIon ? speciesSize : 0;
        } else if constexpr (picType == 2) {
            picConst = &BeamConst;
            picKeys = h_Beam_keys;
            picValues = h_Beam_values;
            Beta = BeamBeta;
            intraRankOffset = (ifIon ? speciesSize : 0) + (ifAlpha ? speciesSize : 0);
        }

        picReal coes[8];
        picReal cx[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
        picReal sx[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
        picReal cy[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
        picReal sy[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
        picReal cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        picReal sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

        int i, j, k, tileId, cellId;
        picReal li, lj, lk;
        picReal x, y, z, vp, pw, mu;
        picReal dx, dy, dz, J, B, N, P;
        picReal*** localN;
        picReal*** globalN;
        picReal*** localP;
        picReal*** globalP;

        Allocator HostAllocator;
        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNxPlusGhost, gridNzPlusGhost, localN, globalN);
        HostAllocator.allocateHostArrays(gridNyPlusGhost, gridNxPlusGhost, gridNzPlusGhost, localP, globalP);

        for (int devId = 0; devId < devNums; devId++) {
            for (int picId = 0; picId < picDev; picId++) {

                cellId = picKeys[devId][picId];
                x = picValues[devId][picId + 0 * picDev];
                y = picValues[devId][picId + 1 * picDev];
                z = picValues[devId][picId + 2 * picDev];
                vp = picValues[devId][picId + 3 * picDev];
                pw = picValues[devId][picId + 5 * picDev];
                mu = picValues[devId][picId + 6 * picDev];

                li = (x - x0PlusGhost) / gridDx;
                lj = (y - y0PlusGhost) / gridDy;
                lk = (z - z0PlusGhost) / gridDz;

                i = std::floor(li);
                j = std::floor(lj);
                k = std::floor(lk);

                dx = li - i;
                dy = lj - j;
                dz = lk - k;

                for (int index = 0; index < 8; index++)
                    coes[index] =
                        (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

                if (NFP == 1) {

                    tileId = cellId / cellNz;

                    J = h_pic2d[tileId][0] * (coes[0] + coes[4]) + h_pic2d[tileId][1] * (coes[1] + coes[5]) +
                        h_pic2d[tileId][2] * (coes[2] + coes[6]) + h_pic2d[tileId][3] * (coes[3] + coes[7]);
                    B = h_pic2d[tileId][4] * (coes[0] + coes[4]) + h_pic2d[tileId][5] * (coes[1] + coes[5]) +
                        h_pic2d[tileId][6] * (coes[2] + coes[6]) + h_pic2d[tileId][7] * (coes[3] + coes[7]);

                } else {

                    tileId = cellId;

                    J = h_pic2d[tileId][0] * coes[0] + h_pic2d[tileId][1] * coes[1] + h_pic2d[tileId][2] * coes[2] +
                        h_pic2d[tileId][3] * coes[3] + h_pic2d[tileId][4] * coes[4] + h_pic2d[tileId][5] * coes[5] +
                        h_pic2d[tileId][6] * coes[6] + h_pic2d[tileId][7] * coes[7];
                    B = h_pic2d[tileId][8] * coes[0] + h_pic2d[tileId][9] * coes[1] + h_pic2d[tileId][10] * coes[2] +
                        h_pic2d[tileId][11] * coes[3] + h_pic2d[tileId][12] * coes[4] + h_pic2d[tileId][13] * coes[5] +
                        h_pic2d[tileId][14] * coes[6] + h_pic2d[tileId][15] * coes[7];
                }

                N = pw / J * B0 * B0 / 2 / MU0 / (MP * VA0 * VA0);

                if constexpr (picType == 0)
                    P = (IonMass * vp * vp + mu * B) * pw / J / 2;
                else if constexpr (picType == 1)
                    P = (AlphaMass * vp * vp + mu * B) * pw / J / 2;
                else if constexpr (picType == 2)
                    P = (BeamMass * vp * vp + mu * B) * pw / J / 2;

                localN[j][i][k] += N * coes[0];
                localN[j][i + 1][k] += N * coes[1];
                localN[j + 1][i][k] += N * coes[2];
                localN[j + 1][i + 1][k] += N * coes[3];
                localN[j][i][k + 1] += N * coes[4];
                localN[j][i + 1][k + 1] += N * coes[5];
                localN[j + 1][i][k + 1] += N * coes[6];
                localN[j + 1][i + 1][k + 1] += N * coes[7];

                localP[j][i][k] += P * coes[0];
                localP[j][i + 1][k] += P * coes[1];
                localP[j + 1][i][k] += P * coes[2];
                localP[j + 1][i + 1][k] += P * coes[3];
                localP[j][i][k + 1] += P * coes[4];
                localP[j][i + 1][k + 1] += P * coes[5];
                localP[j + 1][i][k + 1] += P * coes[6];
                localP[j + 1][i + 1][k + 1] += P * coes[7];
            }
        }

        if constexpr (std::is_same_v<picReal, double>) {
            MPICHECK(MPI_Allreduce(localN[0][0], globalN[0][0], gridNyPlusGhost * gridNxPlusGhost * gridNzPlusGhost,
                                   MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD));
        } else {
            MPICHECK(MPI_Allreduce(localN[0][0], globalN[0][0], gridNyPlusGhost * gridNxPlusGhost * gridNzPlusGhost,
                                   MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD));
        }

        if constexpr (std::is_same_v<picReal, double>) {
            MPICHECK(MPI_Allreduce(localP[0][0], globalP[0][0], gridNyPlusGhost * gridNxPlusGhost * gridNzPlusGhost,
                                   MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD));
        } else {
            MPICHECK(MPI_Allreduce(localP[0][0], globalP[0][0], gridNyPlusGhost * gridNxPlusGhost * gridNzPlusGhost,
                                   MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD));
        }

        for (int j = 0; j < gridNyPlusGhost; j++) {
            for (int k = 0; k < gridNzPlusGhost; k++) {
                globalN[j][0][k] *= 2.0;
                globalN[j][gridNxPlusGhost - 1][k] *= 2.0;
                globalP[j][0][k] *= 2.0;
                globalP[j][gridNxPlusGhost - 1][k] *= 2.0;
            }
            for (int i = 0; i < gridNxPlusGhost; i++) {
                globalN[j][i][gridGhost] += globalN[j][i][gridNz + gridGhost];
                globalN[j][i][gridNz + gridGhost - 1] += globalN[j][i][gridGhost - 1];
                globalP[j][i][gridGhost] += globalP[j][i][gridNz + gridGhost];
                globalP[j][i][gridNz + gridGhost - 1] += globalP[j][i][gridGhost - 1];
            }
        }

        for (int i = 0; i < gridNxPlusGhost; i++) {
            for (int k = 0; k < gridNzPlusGhost; k++) {
                globalN[gridGhost][i][k] += globalN[gridNy + gridGhost][i][k];
                globalN[gridNy + gridGhost - 1][i][k] += globalN[gridGhost - 1][i][k];
                globalP[gridGhost][i][k] += globalP[gridNy + gridGhost][i][k];
                globalP[gridNy + gridGhost - 1][i][k] += globalP[gridGhost - 1][i][k];
            }
        }

        picReal innerP = 0.0;

        for (int j = 0; j < gridNy; j++) {
            for (int k = 0; k < gridNz; k++) {
                innerP += globalP[j + gridGhost][0][k + gridGhost];
            }
        }

        innerP /= gridNy * gridNz;

        *picConst = Beta / innerP;

        std::vector<picReal> density(gridNx);
        std::vector<picReal> pressure(gridNx);

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    globalN[j + gridGhost][i][k + gridGhost] *= *picConst;
                    globalP[j + gridGhost][i][k + gridGhost] *= *picConst * B0 * B0 / 2 / MU0;

                    density[i] += globalN[j + gridGhost][i][k + gridGhost] / (gridNy * gridNz);
                    pressure[i] += globalP[j + gridGhost][i][k + gridGhost] / (gridNy * gridNz);
                }
            }
        }

        HostAllocator.releaseHostArrays(localN, globalN);
        HostAllocator.releaseHostArrays(localP, globalP);

        std::ofstream output;
        std::string fileName;

        if (hostId == 0) {

            if constexpr (picType == 0)
                fileName = initialDir + "/IonDensity.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaDensity.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamDensity.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);
            output.write(reinterpret_cast<char*>(density.data()), sizeof(picReal) * density.size());
            output.close();

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPressure.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPressure.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPressure.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);
            output.write(reinterpret_cast<char*>(pressure.data()), sizeof(picReal) * pressure.size());
            output.close();
        }

        const int enabledCount = (ifIon ? 1 : 0) + (ifAlpha ? 1 : 0) + (ifBeam ? 1 : 0);
        const size_t rankSize = enabledCount * speciesSize;
        const size_t fileSize = (size_t)hostNums * rankSize;
        const size_t offset = (size_t)hostId * rankSize + intraRankOffset;
        const std::string picFile = initialDir + "/PICContinue_0.bin";

        auto writeBytes = [&](MPI_File fileHandle, size_t offset, const void* data, size_t bytes) {
            constexpr size_t chunkBytes = 1ULL << 30;
            const char* ptr = reinterpret_cast<const char*>(data);

            for (size_t done = 0; done < bytes;) {
                const size_t chunk = (bytes - done > chunkBytes) ? chunkBytes : bytes - done;
                MPICHECK(MPI_File_write_at_all(fileHandle, (MPI_Offset)(offset + done), const_cast<char*>(ptr + done),
                                               (int)chunk, MPI_BYTE, MPI_STATUS_IGNORE));
                done += chunk;
            }
        };

        MPI_File fileHandle;
        MPICHECK(MPI_File_open(MPI_COMM_WORLD, picFile.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL,
                               &fileHandle));
        MPICHECK(MPI_File_set_size(fileHandle, (MPI_Offset)fileSize));

        writeBytes(fileHandle, offset, picConst, sizeof(picReal));
        writeBytes(fileHandle, offset + sizeof(picReal), picKeys[0], keysBytes);
        writeBytes(fileHandle, offset + sizeof(picReal) + keysBytes, picValues[0], valuesBytes);

        MPICHECK(MPI_File_close(&fileHandle));

        if (hostId == 0) {

            if constexpr (picType == 0)
                std::cout << BOLDYELLOW << "IonConst for computing pressure: " << std::setprecision(10) << IonConst
                          << "." << RESET << std::endl;
            else if constexpr (picType == 1)
                std::cout << BOLDYELLOW << "AlphaConst for computing pressure: " << std::setprecision(10) << AlphaConst
                          << "." << RESET << std::endl;
            else if constexpr (picType == 2)
                std::cout << BOLDYELLOW << "BeamConst for computing pressure: " << std::setprecision(10) << BeamConst
                          << "." << RESET << std::endl;

            logDone();
        }
    }

    template <int picType, int disType, int spaceType, int velocityType, int gridE, int gridPphi, int gridLambda,
              int ppcPhase>
    void computePhaseSpaceF0(std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute phase space f0 of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute phase space f0 of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute phase space f0 of beam particles.");
        }

        double minE, maxE, dE;
        double minPphi, maxPphi, dPphi;
        double minLambda, maxLambda, dLambda;
        double Mass, Char, Vmin, Vmax, Vb, DeltaV, Lambda0, DeltaLambda2, partConst;
        picReal* range;

        double drho = RHO1 - RHO0;
        double psitmax = PSITMAX / (B0 * L0 * L0);
        double cm = VA0 / (L0 * (QE * B0 / MP));

        if constexpr (picType == 0) {

            range = IonEPphiLambda;
            Mass = IonMass;
            Char = IonChar;
            Vmin = IonVmin;
            Vmax = IonVmax;
            Vb = IonVb;
            DeltaV = IonDeltaV;
            Lambda0 = IonLambda0;
            DeltaLambda2 = IonDeltaLambda2;
            partConst = IonConst;

        } else if constexpr (picType == 1) {

            range = AlphaEPphiLambda;
            Mass = AlphaMass;
            Char = AlphaChar;
            Vmin = AlphaVmin;
            Vmax = AlphaVmax;
            Vb = AlphaVb;
            DeltaV = AlphaDeltaV;
            Lambda0 = AlphaLambda0;
            DeltaLambda2 = AlphaDeltaLambda2;
            partConst = AlphaConst;

        } else if constexpr (picType == 2) {

            range = BeamEPphiLambda;
            Mass = BeamMass;
            Char = BeamChar;
            Vmin = BeamVmin;
            Vmax = BeamVmax;
            Vb = BeamVb;
            DeltaV = BeamDeltaV;
            Lambda0 = BeamLambda0;
            DeltaLambda2 = BeamDeltaLambda2;
            partConst = BeamConst;
        }

        minE = range[0];
        maxE = range[1];
        minPphi = range[2];
        maxPphi = range[3];
        minLambda = range[4];
        maxLambda = range[5];

        dE = (maxE - minE) / (gridE - 1);
        dPphi = (maxPphi - minPphi) / (gridPphi - 1);
        dLambda = (maxLambda - minLambda) / (gridLambda - 1);

        size_t picPhase = (size_t)gridE * gridPphi * gridLambda * ppcPhase / hostNums;

        double*** phaseSpaceF0;
        Allocator HostAllocator;
        HostAllocator.allocateHostArrays(gridE, gridPphi, gridLambda, phaseSpaceF0);

        const size_t f0Len = (size_t)gridE * gridPphi * gridLambda;
        std::vector<std::vector<double>> localF0(devNums, std::vector<double>(f0Len, 0.0));

        double Jmax, Jvmax;
        Jmax = 0.0;
        Jvmax = std::pow(Vmax, 2.0);

        using tempField = std::vector<std::vector<std::vector<double>>>;

        tempField tempQ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempPsip(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempJ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempB(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempN(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempT(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempSFAcovyz(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempSFAcovzz(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempQ[i][j + 1][k + 1] = q[i][j][equilK];
                    tempPsip[i][j + 1][k + 1] = psip[i][j][equilK];
                    tempJ[i][j + 1][k + 1] = J[i][j][equilK];
                    tempB[i][j + 1][k + 1] = B[i][j][equilK];

                    if constexpr (picType == 0) {
                        tempN[i][j + 1][k + 1] = Ni[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ti[i][j][equilK];
                    } else if constexpr (picType == 1) {
                        tempN[i][j + 1][k + 1] = Na[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ta[i][j][equilK];
                    } else if constexpr (picType == 2) {
                        tempN[i][j + 1][k + 1] = Nb[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Tb[i][j][equilK];
                    }

                    if constexpr (spaceType == 0) {
                        if (tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1];
                    } else if constexpr (spaceType == 1) {
                        if (tempJ[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1];
                    }
                }
            }
        }

        auto fillTempGhost = [&](tempField& field) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 1; k <= gridNz; k++) {
                    field[i][0][k] = field[i][gridNy][k];
                    field[i][gridNy + 1][k] = field[i][1][k];
                }

                for (int j = 0; j < gridNy + 2; j++) {
                    field[i][j][0] = field[i][j][gridNz];
                    field[i][j][gridNz + 1] = field[i][j][1];
                }
            }
        };

        fillTempGhost(tempQ);
        fillTempGhost(tempPsip);
        fillTempGhost(tempJ);
        fillTempGhost(tempB);
        fillTempGhost(tempN);
        fillTempGhost(tempT);

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy + 2; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempSFAcovyz[i][j][k + 1] = SFAcovyz[i][j + gridGhost - 1][equilK];
                    tempSFAcovzz[i][j][k + 1] = SFAcovzz[i][j + gridGhost - 1][equilK];
                }
            }
        }

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy + 2; j++) {
                tempSFAcovyz[i][j][0] = tempSFAcovyz[i][j][gridNz];
                tempSFAcovyz[i][j][gridNz + 1] = tempSFAcovyz[i][j][1];
                tempSFAcovzz[i][j][0] = tempSFAcovzz[i][j][gridNz];
                tempSFAcovzz[i][j][gridNz + 1] = tempSFAcovzz[i][j][1];
            }
        }

        auto interp3d = [&](const tempField& field, double x, double y, double z) {
            double li = (x - x0) / gridDx;
            double lj = (y - y0 + 0.5 * gridDy) / gridDy;
            double lk = (z - z0 + 0.5 * gridDz) / gridDz;
            int i = std::floor(li);
            int j = std::floor(lj);
            int k = std::floor(lk);
            double dx = li - i;
            double dy = lj - j;
            double dz = lk - k;

            double coes[8] = {};
            double cx[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
            double sx[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
            double cy[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
            double sy[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
            double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
            double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

            double result = 0.0;

            for (int index = 0; index < 8; index++)
                coes[index] =
                    (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

            result = field[i][j][k] * coes[0] + field[i][j + 1][k] * coes[1] + field[i + 1][j][k] * coes[2] +
                     field[i + 1][j + 1][k] * coes[3] + field[i][j][k + 1] * coes[4] +
                     field[i][j + 1][k + 1] * coes[5] + field[i + 1][j][k + 1] * coes[6] +
                     field[i + 1][j + 1][k + 1] * coes[7];

            return result;
        };

        std::vector<Rand01> xrand(devNums);
        std::vector<Rand01> yrand(devNums);
        std::vector<Rand01> zrand(devNums);
        std::vector<Rand01> Jrand(devNums);

        std::vector<Rand01> vrand(devNums);
        std::vector<Rand01> vprand(devNums);
        std::vector<Rand01> Jvrand(devNums);

        std::vector<RandNormal> vparand(devNums);
        std::vector<Rand01> vperand(devNums);

        double cx[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
        double sx[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
        double cy[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
        double sy[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
        double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

#pragma omp parallel for num_threads(devNums)
        for (int devId = 0; devId < devNums; devId++) {

            auto& local = localF0[devId];
            const size_t picNums = picPhase / devNums;

            for (size_t picId = 0; picId < picNums; picId++) {

                if (hostId == 0)
                    if (devId == 0)
                        if (picId % (picNums / 4) == 0)
                            std::cout << BOLDGREEN << 100 * picId / picNums << "%" << RESET << std::endl;

                int i, j, k;
                double li, lj, lk;
                double dx, dy, dz;
                double q, psip, J, B, N, T, SFAcovyz, SFAcovzz, SFAcov;
                double v, Jv, E, Pphi, Lambda;
                double x, y, z, vp, mu, pw;
                double coes[8];

                if constexpr (spaceType == 0) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        N = interp3d(tempN, x, y, z);
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= N * J / Jmax);
                } else if constexpr (spaceType == 1) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= J / Jmax);
                }

                q = interp3d(tempQ, x, y, z);
                psip = interp3d(tempPsip, x, y, z);
                SFAcovyz = interp3d(tempSFAcovyz, x, y, z);
                SFAcovzz = interp3d(tempSFAcovzz, x, y, z);
                B = interp3d(tempB, x, y, z);
                N = interp3d(tempN, x, y, z);
                T = interp3d(tempT, x, y, z);

                if (NFP == 1)
                    SFAcov = SFAcovyz;
                else
                    SFAcov = SFAcovyz + q * SFAcovzz;

                if constexpr (velocityType == 0) {

                    if constexpr (disType == 0) {

                        double vth = std::sqrt(T * KEV / (Mass * MP * std::pow(VA0, 2.0)));
                        double vpara, vperp;

                        do {
                            vpara = vth * vparand[devId]();
                            vperp = vth * std::sqrt(-2.0 * std::log(1.0 - vperand[devId]()));
                            if constexpr (picType == 2)
                                vpara = std::fabs(vpara);
                            v = std::sqrt(std::pow(vpara, 2.0) + std::pow(vperp, 2.0));
                        } while (v <= Vmin || v >= Vmax);

                        vp = vpara;
                        mu = 0.5 * Mass * std::pow(vperp, 2.0) / B;
                        Lambda = mu / (0.5 * Mass * std::pow(v, 2.0));

                    } else if constexpr (disType == 1) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 2) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 3) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (Jvrand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 4) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (vperand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;
                    }

                    pw = N;

                } else if constexpr (velocityType == 1) {

                    do {
                        v = Vmax * vrand[devId]();
                        Jv = std::pow(v, 2.0);
                    } while (v <= Vmin || Jvrand[devId]() >= Jv / Jvmax);

                    if constexpr (picType == 2)
                        Lambda = vprand[devId]();
                    else
                        Lambda = 2.0 * vprand[devId]() - 1.0;
                    vp = v * Lambda;
                    mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(Lambda, 2.0)) / B;
                    Lambda = (1.0 - std::pow(Lambda, 2.0)) / B;

                    if constexpr (disType == 0)
                        pw = N * std::pow(T, -1.5) *
                             std::exp(-0.5 * Mass * std::pow(v, 2.0) * MP * std::pow(VA0, 2.0) / (T * KEV));
                    else if constexpr (disType == 1)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0));
                    else if constexpr (disType == 2)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) * (1.0 + std::erf((Vb - v) / DeltaV));
                    else if constexpr (disType == 3)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2);
                    else if constexpr (disType == 4)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2) *
                             (1.0 + std::erf((Vb - v) / DeltaV));
                }

                E = 0.5 * Mass * std::pow(v, 2.0);
                Pphi = cm * Mass * vp * 2 * psitmax * drho * (RHO0 + x * drho) * SFAcov / (q * J * B) - Char * psip;
                Lambda = mu / E;

                if constexpr (spaceType == 0)
                    pw /= N;
                else if constexpr (spaceType == 1)
                    pw *= 1.0;

                li = (E - minE) / dE;
                lj = (Pphi - minPphi) / dPphi;
                lk = (Lambda - minLambda) / dLambda;

                i = std::floor(li);
                j = std::floor(lj);
                k = std::floor(lk);

                dx = li - i;
                dy = lj - j;
                dz = lk - k;

                if (i == gridE - 1) {
                    i--;
                    dx = 1;
                }
                if (j == gridPphi - 1) {
                    j--;
                    dy = 1;
                }
                if (k == gridLambda - 1) {
                    k--;
                    dz = 1;
                }

                for (int index = 0; index < 8; index++)
                    coes[index] =
                        (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

                const size_t strideE = (size_t)gridPphi * gridLambda;
                const size_t strideP = gridLambda;
                const size_t index = (size_t)i * strideE + (size_t)j * strideP + k;

                local[index] += pw * coes[0];
                local[index + strideE] += pw * coes[1];
                local[index + strideP] += pw * coes[2];
                local[index + strideE + strideP] += pw * coes[3];
                local[index + 1] += pw * coes[4];
                local[index + strideE + 1] += pw * coes[5];
                local[index + strideP + 1] += pw * coes[6];
                local[index + strideE + strideP + 1] += pw * coes[7];
            }
        }

        if (hostId == 0)
            std::cout << BOLDGREEN << 100 << "%" << RESET << std::endl;

        double* f0 = phaseSpaceF0[0][0];

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < f0Len; index++) {
            double sum = 0.0;
            for (int devId = 0; devId < devNums; devId++)
                sum += localF0[devId][index];
            f0[index] = sum;
        }

        MPICHECK(MPI_Allreduce(MPI_IN_PLACE, phaseSpaceF0[0][0], gridE * gridPphi * gridLambda, MPI_DOUBLE, MPI_SUM,
                               MPI_COMM_WORLD));

        for (int i = 0; i < gridE; i++) {
            for (int j = 0; j < gridPphi; j++) {
                for (int k = 0; k < gridLambda; k++) {

                    bool isVertex =
                        (i == 0 || i == gridE - 1) && (j == 0 || j == gridPphi - 1) && (k == 0 || k == gridLambda - 1);

                    bool isEdge = ((i == 0 || i == gridE - 1) && (j == 0 || j == gridPphi - 1)) ||
                                  ((i == 0 || i == gridE - 1) && (k == 0 || k == gridLambda - 1)) ||
                                  ((j == 0 || j == gridPphi - 1) && (k == 0 || k == gridLambda - 1));

                    bool isFace =
                        (i == 0 || i == gridE - 1 || j == 0 || j == gridPphi - 1 || k == 0 || k == gridLambda - 1);

                    if (isVertex)
                        phaseSpaceF0[i][j][k] *= 8;
                    else if (isEdge)
                        phaseSpaceF0[i][j][k] *= 4;
                    else if (isFace)
                        phaseSpaceF0[i][j][k] *= 2;
                }
            }
        }

        const double f0Scale = (static_cast<double>(gridNx) * gridNy * gridNz * ppcNums) /
                               (static_cast<double>(gridE) * gridPphi * gridLambda * ppcPhase) * partConst * tubes;

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < f0Len; index++)
            f0[index] *= f0Scale;

        if (hostId == 0) {

            std::ofstream output;
            std::string fileName;

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPhaseSpaceF0.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPhaseSpaceF0.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPhaseSpaceF0.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);

            output.write(reinterpret_cast<char*>(phaseSpaceF0[0][0]), sizeof(double) * gridE * gridPphi * gridLambda);

            output.close();

            logDone();
        }

        HostAllocator.releaseHostArrays(phaseSpaceF0);
    }
    template <int picType, int disType, int spaceType, int velocityType, int gridVpara, int gridVperp, int ppcPitch>
    void computePitchSpaceF0(std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute pitch space f0 of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute pitch space f0 of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute pitch space f0 of beam particles.");
        }

        double minVpara, maxVpara, dVpara;
        double minVperp, maxVperp, dVperp;
        double Mass, Vmin, Vmax, Vb, DeltaV, Lambda0, DeltaLambda2, partConst;

        if constexpr (picType == 0) {

            Mass = IonMass;
            Vmin = IonVmin;
            Vmax = IonVmax;
            Vb = IonVb;
            DeltaV = IonDeltaV;
            Lambda0 = IonLambda0;
            DeltaLambda2 = IonDeltaLambda2;
            partConst = IonConst;

        } else if constexpr (picType == 1) {

            Mass = AlphaMass;
            Vmin = AlphaVmin;
            Vmax = AlphaVmax;
            Vb = AlphaVb;
            DeltaV = AlphaDeltaV;
            Lambda0 = AlphaLambda0;
            DeltaLambda2 = AlphaDeltaLambda2;
            partConst = AlphaConst;

        } else if constexpr (picType == 2) {

            Mass = BeamMass;
            Vmin = BeamVmin;
            Vmax = BeamVmax;
            Vb = BeamVb;
            DeltaV = BeamDeltaV;
            Lambda0 = BeamLambda0;
            DeltaLambda2 = BeamDeltaLambda2;
            partConst = BeamConst;
        }

        minVpara = (picType == 2) ? 0.0 : -Vmax;
        maxVpara = Vmax;
        minVperp = 0.0;
        maxVperp = Vmax;

        dVpara = (maxVpara - minVpara) / (gridVpara - 1);
        dVperp = (maxVperp - minVperp) / (gridVperp - 1);

        size_t picPitch = (size_t)gridVpara * gridVperp * ppcPitch / hostNums;

        double** pitchSpaceF0;
        Allocator HostAllocator;
        HostAllocator.allocateHostArrays(gridVpara, gridVperp, pitchSpaceF0);

        const size_t f0Len = (size_t)gridVpara * gridVperp;
        std::vector<std::vector<double>> localF0(devNums, std::vector<double>(f0Len, 0.0));

        double Jmax, Jvmax;
        Jmax = 0.0;
        Jvmax = std::pow(Vmax, 2.0);

        using tempField = std::vector<std::vector<std::vector<double>>>;

        tempField tempJ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempB(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempN(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempT(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempJ[i][j + 1][k + 1] = J[i][j][equilK];
                    tempB[i][j + 1][k + 1] = B[i][j][equilK];

                    if constexpr (picType == 0) {
                        tempN[i][j + 1][k + 1] = Ni[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ti[i][j][equilK];
                    } else if constexpr (picType == 1) {
                        tempN[i][j + 1][k + 1] = Na[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Ta[i][j][equilK];
                    } else if constexpr (picType == 2) {
                        tempN[i][j + 1][k + 1] = Nb[i][j][equilK] * 1.0e-19;
                        tempT[i][j + 1][k + 1] = Tb[i][j][equilK];
                    }

                    if constexpr (spaceType == 0) {
                        if (tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1] * tempN[i][j + 1][k + 1];
                    } else if constexpr (spaceType == 1) {
                        if (tempJ[i][j + 1][k + 1] > Jmax)
                            Jmax = tempJ[i][j + 1][k + 1];
                    }
                }
            }
        }

        auto fillTempGhost = [&](tempField& field) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 1; k <= gridNz; k++) {
                    field[i][0][k] = field[i][gridNy][k];
                    field[i][gridNy + 1][k] = field[i][1][k];
                }

                for (int j = 0; j < gridNy + 2; j++) {
                    field[i][j][0] = field[i][j][gridNz];
                    field[i][j][gridNz + 1] = field[i][j][1];
                }
            }
        };

        fillTempGhost(tempJ);
        fillTempGhost(tempB);
        fillTempGhost(tempN);
        fillTempGhost(tempT);

        auto interp3d = [&](const tempField& field, double x, double y, double z) {
            double li = (x - x0) / gridDx;
            double lj = (y - y0 + 0.5 * gridDy) / gridDy;
            double lk = (z - z0 + 0.5 * gridDz) / gridDz;
            int i = std::floor(li);
            int j = std::floor(lj);
            int k = std::floor(lk);
            double dx = li - i;
            double dy = lj - j;
            double dz = lk - k;

            double coes[8] = {};
            double cx[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
            double sx[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
            double cy[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
            double sy[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
            double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
            double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

            double result = 0.0;

            for (int index = 0; index < 8; index++)
                coes[index] =
                    (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

            result = field[i][j][k] * coes[0] + field[i][j + 1][k] * coes[1] + field[i + 1][j][k] * coes[2] +
                     field[i + 1][j + 1][k] * coes[3] + field[i][j][k + 1] * coes[4] +
                     field[i][j + 1][k + 1] * coes[5] + field[i + 1][j][k + 1] * coes[6] +
                     field[i + 1][j + 1][k + 1] * coes[7];

            return result;
        };

        std::vector<Rand01> xrand(devNums);
        std::vector<Rand01> yrand(devNums);
        std::vector<Rand01> zrand(devNums);
        std::vector<Rand01> Jrand(devNums);

        std::vector<Rand01> vrand(devNums);
        std::vector<Rand01> vprand(devNums);
        std::vector<Rand01> Jvrand(devNums);

        std::vector<RandNormal> vparand(devNums);
        std::vector<Rand01> vperand(devNums);

        double cx[4] = {1.0, 0.0, 1.0, 0.0};
        double sx[4] = {-1.0, 1.0, -1.0, 1.0};
        double cy[4] = {1.0, 1.0, 0.0, 0.0};
        double sy[4] = {-1.0, -1.0, 1.0, 1.0};

#pragma omp parallel for num_threads(devNums)
        for (int devId = 0; devId < devNums; devId++) {

            auto& local = localF0[devId];
            const size_t picNums = picPitch / devNums;

            for (size_t picId = 0; picId < picNums; picId++) {

                if (hostId == 0)
                    if (devId == 0)
                        if (picId % (picNums / 4) == 0)
                            std::cout << BOLDGREEN << 100 * picId / picNums << "%" << RESET << std::endl;

                int i, j;
                double li, lj;
                double dx, dy;
                double J, B, N, T;
                double v, Jv;
                double x, y, z, vp, mu, pw;
                double vpara, vperp;
                double coes[4];

                if constexpr (spaceType == 0) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        N = interp3d(tempN, x, y, z);
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= N * J / Jmax);
                } else if constexpr (spaceType == 1) {
                    do {
                        x = x0 + (x1 - x0) * xrand[devId]();
                        y = y0 + (y1 - y0) * yrand[devId]();
                        z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                        J = interp3d(tempJ, x, y, z);
                    } while (Jrand[devId]() >= J / Jmax);
                }

                B = interp3d(tempB, x, y, z);
                N = interp3d(tempN, x, y, z);
                T = interp3d(tempT, x, y, z);

                if constexpr (velocityType == 0) {

                    if constexpr (disType == 0) {

                        double vth = std::sqrt(T * KEV / (Mass * MP * std::pow(VA0, 2.0)));

                        do {
                            vpara = vth * vparand[devId]();
                            vperp = vth * std::sqrt(-2.0 * std::log(1.0 - vperand[devId]()));
                            if constexpr (picType == 2)
                                vpara = std::fabs(vpara);
                            v = std::sqrt(std::pow(vpara, 2.0) + std::pow(vperp, 2.0));
                        } while (v <= Vmin || v >= Vmax);

                        vp = vpara;
                        mu = 0.5 * Mass * std::pow(vperp, 2.0) / B;

                    } else if constexpr (disType == 1) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(pitch, 2.0)) / B;

                    } else if constexpr (disType == 2) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch;
                        if constexpr (picType == 2)
                            pitch = vprand[devId]();
                        else
                            pitch = 2.0 * vprand[devId]() - 1.0;

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(pitch, 2.0)) / B;

                    } else if constexpr (disType == 3) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);
                        double U = vrand[devId]();
                        v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);

                        double pitch, Lambda;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (Jvrand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;

                    } else if constexpr (disType == 4) {

                        double Vmin3 = std::pow(Vmin, 3.0);
                        double Vmax3 = std::pow(Vmax, 3.0);
                        double T3 = std::pow(T, 3.0);

                        do {
                            double U = vrand[devId]();
                            v = std::pow((Vmin3 + T3) * std::pow((Vmax3 + T3) / (Vmin3 + T3), U) - T3, 1.0 / 3.0);
                        } while (Jvrand[devId]() >= 0.5 * (1.0 + std::erf((Vb - v) / DeltaV)));

                        double pitch, Lambda;
                        do {
                            if constexpr (picType == 2)
                                pitch = vprand[devId]();
                            else
                                pitch = 2.0 * vprand[devId]() - 1.0;
                            Lambda = (1.0 - std::pow(pitch, 2.0)) / B;
                        } while (vperand[devId]() >= std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2));

                        vp = v * pitch;
                        mu = 0.5 * Mass * std::pow(v, 2.0) * Lambda;
                    }

                    pw = N;

                } else if constexpr (velocityType == 1) {

                    do {
                        v = Vmax * vrand[devId]();
                        Jv = std::pow(v, 2.0);
                    } while (v <= Vmin || Jvrand[devId]() >= Jv / Jvmax);

                    double pitch;
                    if constexpr (picType == 2)
                        pitch = vprand[devId]();
                    else
                        pitch = 2.0 * vprand[devId]() - 1.0;
                    vp = v * pitch;
                    mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(pitch, 2.0)) / B;
                    double Lambda = (1.0 - std::pow(pitch, 2.0)) / B;

                    if constexpr (disType == 0)
                        pw = N * std::pow(T, -1.5) *
                             std::exp(-0.5 * Mass * std::pow(v, 2.0) * MP * std::pow(VA0, 2.0) / (T * KEV));
                    else if constexpr (disType == 1)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0));
                    else if constexpr (disType == 2)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) * (1.0 + std::erf((Vb - v) / DeltaV));
                    else if constexpr (disType == 3)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2);
                    else if constexpr (disType == 4)
                        pw = N / (std::pow(v, 3.0) + std::pow(T, 3.0)) *
                             std::exp(-std::pow(Lambda - Lambda0, 2.0) / DeltaLambda2) *
                             (1.0 + std::erf((Vb - v) / DeltaV));
                }

                vpara = vp;
                vperp = std::sqrt(2.0 * mu * B / Mass);

                if constexpr (spaceType == 0)
                    pw /= N;
                else if constexpr (spaceType == 1)
                    pw *= 1.0;

                li = (vpara - minVpara) / dVpara;
                lj = (vperp - minVperp) / dVperp;

                i = std::floor(li);
                j = std::floor(lj);

                dx = li - i;
                dy = lj - j;

                if (i == gridVpara - 1) {
                    i--;
                    dx = 1;
                }
                if (j == gridVperp - 1) {
                    j--;
                    dy = 1;
                }

                for (int index = 0; index < 4; index++)
                    coes[index] = (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy);

                const size_t strideV = gridVperp;
                const size_t index = (size_t)i * strideV + j;

                local[index] += pw * coes[0];
                local[index + strideV] += pw * coes[1];
                local[index + 1] += pw * coes[2];
                local[index + strideV + 1] += pw * coes[3];
            }
        }

        if (hostId == 0)
            std::cout << BOLDGREEN << 100 << "%" << RESET << std::endl;

        double* f0 = pitchSpaceF0[0];

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < f0Len; index++) {
            double sum = 0.0;
            for (int devId = 0; devId < devNums; devId++)
                sum += localF0[devId][index];
            f0[index] = sum;
        }

        MPICHECK(
            MPI_Allreduce(MPI_IN_PLACE, pitchSpaceF0[0], gridVpara * gridVperp, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD));

        for (int i = 0; i < gridVpara; i++) {
            for (int j = 0; j < gridVperp; j++) {

                bool isCorner = (i == 0 || i == gridVpara - 1) && (j == 0 || j == gridVperp - 1);

                bool isEdge = (i == 0 || i == gridVpara - 1 || j == 0 || j == gridVperp - 1);

                if (isCorner)
                    pitchSpaceF0[i][j] *= 4;
                else if (isEdge)
                    pitchSpaceF0[i][j] *= 2;
            }
        }

        const double f0Scale = (static_cast<double>(gridNx) * gridNy * gridNz * ppcNums) /
                               (static_cast<double>(gridVpara) * gridVperp * ppcPitch) * partConst * tubes;

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < f0Len; index++)
            f0[index] *= f0Scale;

        if (hostId == 0) {

            std::ofstream output;
            std::string fileName;

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPitchSpaceF0.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPitchSpaceF0.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPitchSpaceF0.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);

            output.write(reinterpret_cast<char*>(pitchSpaceF0[0]), sizeof(double) * gridVpara * gridVperp);

            output.close();

            logDone();
        }

        HostAllocator.releaseHostArrays(pitchSpaceF0);
    }
    template <int picType, int gridE, int gridPphi, int gridLambda, int ppcPhase>
    void computePhaseSpaceJacobian(std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute phase space jacobian of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute phase space jacobian of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute phase space jacobian of beam particles.");
        }

        double minE, maxE, dE;
        double minPphi, maxPphi, dPphi;
        double minLambda, maxLambda, dLambda;
        double Mass, Char, Vmin, Vmax;
        picReal* range;

        double drho = RHO1 - RHO0;
        double psitmax = PSITMAX / (B0 * L0 * L0);
        double cm = VA0 / (L0 * (QE * B0 / MP));

        if constexpr (picType == 0) {

            range = IonEPphiLambda;
            Mass = IonMass;
            Char = IonChar;
            Vmin = IonVmin;
            Vmax = IonVmax;

        } else if constexpr (picType == 1) {

            range = AlphaEPphiLambda;
            Mass = AlphaMass;
            Char = AlphaChar;
            Vmin = AlphaVmin;
            Vmax = AlphaVmax;

        } else if constexpr (picType == 2) {

            range = BeamEPphiLambda;
            Mass = BeamMass;
            Char = BeamChar;
            Vmin = BeamVmin;
            Vmax = BeamVmax;
        }

        minE = range[0];
        maxE = range[1];
        minPphi = range[2];
        maxPphi = range[3];
        minLambda = range[4];
        maxLambda = range[5];

        dE = (maxE - minE) / (gridE - 1);
        dPphi = (maxPphi - minPphi) / (gridPphi - 1);
        dLambda = (maxLambda - minLambda) / (gridLambda - 1);

        size_t picPhase = (size_t)gridE * gridPphi * gridLambda * ppcPhase / hostNums;

        double*** phaseSpaceJacobian;
        Allocator HostAllocator;
        HostAllocator.allocateHostArrays(gridE, gridPphi, gridLambda, phaseSpaceJacobian);

        const size_t jacobianLen = (size_t)gridE * gridPphi * gridLambda;
        std::vector<std::vector<double>> localJacobian(devNums, std::vector<double>(jacobianLen, 0.0));

        double Jmax, Jvmax;
        Jmax = 0.0;
        Jvmax = std::pow(Vmax, 2.0);

        using tempField = std::vector<std::vector<std::vector<double>>>;

        tempField tempQ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempPsip(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempJ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempB(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempSFAcovyz(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));
        tempField tempSFAcovzz(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempQ[i][j + 1][k + 1] = q[i][j][equilK];
                    tempPsip[i][j + 1][k + 1] = psip[i][j][equilK];
                    tempJ[i][j + 1][k + 1] = J[i][j][equilK];
                    tempB[i][j + 1][k + 1] = B[i][j][equilK];

                    if (tempJ[i][j + 1][k + 1] > Jmax)
                        Jmax = tempJ[i][j + 1][k + 1];
                }
            }
        }

        auto fillTempGhost = [&](tempField& field) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 1; k <= gridNz; k++) {
                    field[i][0][k] = field[i][gridNy][k];
                    field[i][gridNy + 1][k] = field[i][1][k];
                }

                for (int j = 0; j < gridNy + 2; j++) {
                    field[i][j][0] = field[i][j][gridNz];
                    field[i][j][gridNz + 1] = field[i][j][1];
                }
            }
        };

        fillTempGhost(tempQ);
        fillTempGhost(tempPsip);
        fillTempGhost(tempJ);
        fillTempGhost(tempB);

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy + 2; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempSFAcovyz[i][j][k + 1] = SFAcovyz[i][j + gridGhost - 1][equilK];
                    tempSFAcovzz[i][j][k + 1] = SFAcovzz[i][j + gridGhost - 1][equilK];
                }
            }
        }

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy + 2; j++) {
                tempSFAcovyz[i][j][0] = tempSFAcovyz[i][j][gridNz];
                tempSFAcovyz[i][j][gridNz + 1] = tempSFAcovyz[i][j][1];
                tempSFAcovzz[i][j][0] = tempSFAcovzz[i][j][gridNz];
                tempSFAcovzz[i][j][gridNz + 1] = tempSFAcovzz[i][j][1];
            }
        }

        auto interp3d = [&](const tempField& field, double x, double y, double z) {
            double li = (x - x0) / gridDx;
            double lj = (y - y0 + 0.5 * gridDy) / gridDy;
            double lk = (z - z0 + 0.5 * gridDz) / gridDz;
            int i = std::floor(li);
            int j = std::floor(lj);
            int k = std::floor(lk);
            double dx = li - i;
            double dy = lj - j;
            double dz = lk - k;

            double coes[8] = {};
            double cx[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
            double sx[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
            double cy[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
            double sy[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
            double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
            double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

            double result = 0.0;

            for (int index = 0; index < 8; index++)
                coes[index] =
                    (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

            result = field[i][j][k] * coes[0] + field[i][j + 1][k] * coes[1] + field[i + 1][j][k] * coes[2] +
                     field[i + 1][j + 1][k] * coes[3] + field[i][j][k + 1] * coes[4] +
                     field[i][j + 1][k + 1] * coes[5] + field[i + 1][j][k + 1] * coes[6] +
                     field[i + 1][j + 1][k + 1] * coes[7];

            return result;
        };

        std::vector<Rand01> xrand(devNums);
        std::vector<Rand01> yrand(devNums);
        std::vector<Rand01> zrand(devNums);
        std::vector<Rand01> Jrand(devNums);

        std::vector<Rand01> vrand(devNums);
        std::vector<Rand01> vprand(devNums);
        std::vector<Rand01> Jvrand(devNums);

        double cx[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
        double sx[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
        double cy[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
        double sy[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
        double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

#pragma omp parallel for num_threads(devNums)
        for (int devId = 0; devId < devNums; devId++) {

            auto& local = localJacobian[devId];
            const size_t picNums = picPhase / devNums;

            for (size_t picId = 0; picId < picNums; picId++) {

                if (hostId == 0)
                    if (devId == 0)
                        if (picId % (picNums / 4) == 0)
                            std::cout << BOLDGREEN << 100 * picId / picNums << "%" << RESET << std::endl;

                int i, j, k;
                double li, lj, lk;
                double dx, dy, dz;
                double q, psip, J, B, SFAcovyz, SFAcovzz, SFAcov;
                double v, Jv, E, Pphi, Lambda;
                double x, y, z, vp, mu;
                double coes[8];

                do {
                    x = x0 + (x1 - x0) * xrand[devId]();
                    y = y0 + (y1 - y0) * yrand[devId]();
                    z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                    J = interp3d(tempJ, x, y, z);
                } while (Jrand[devId]() >= J / Jmax);

                do {
                    v = Vmax * vrand[devId]();
                    Jv = std::pow(v, 2.0);
                } while (v <= Vmin || Jvrand[devId]() >= Jv / Jvmax);

                q = interp3d(tempQ, x, y, z);
                psip = interp3d(tempPsip, x, y, z);
                SFAcovyz = interp3d(tempSFAcovyz, x, y, z);
                SFAcovzz = interp3d(tempSFAcovzz, x, y, z);
                J = interp3d(tempJ, x, y, z);
                B = interp3d(tempB, x, y, z);

                if (NFP == 1)
                    SFAcov = SFAcovyz;
                else
                    SFAcov = SFAcovyz + q * SFAcovzz;

                if constexpr (picType == 2)
                    Lambda = vprand[devId]();
                else
                    Lambda = 2.0 * vprand[devId]() - 1.0;
                vp = v * Lambda;
                mu = 0.5 * Mass * std::pow(v, 2.0) * (1.0 - std::pow(Lambda, 2.0)) / B;

                E = 0.5 * Mass * std::pow(v, 2.0);
                Pphi = cm * Mass * vp * 2 * psitmax * drho * (RHO0 + x * drho) * SFAcov / (q * J * B) - Char * psip;
                Lambda = mu / E;

                li = (E - minE) / dE;
                lj = (Pphi - minPphi) / dPphi;
                lk = (Lambda - minLambda) / dLambda;

                i = std::floor(li);
                j = std::floor(lj);
                k = std::floor(lk);

                dx = li - i;
                dy = lj - j;
                dz = lk - k;

                if (i == gridE - 1) {
                    i--;
                    dx = 1;
                }
                if (j == gridPphi - 1) {
                    j--;
                    dy = 1;
                }
                if (k == gridLambda - 1) {
                    k--;
                    dz = 1;
                }

                for (int index = 0; index < 8; index++)
                    coes[index] =
                        (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

                const size_t strideE = (size_t)gridPphi * gridLambda;
                const size_t strideP = gridLambda;
                const size_t index = (size_t)i * strideE + (size_t)j * strideP + k;

                local[index] += coes[0];
                local[index + strideE] += coes[1];
                local[index + strideP] += coes[2];
                local[index + strideE + strideP] += coes[3];
                local[index + 1] += coes[4];
                local[index + strideE + 1] += coes[5];
                local[index + strideP + 1] += coes[6];
                local[index + strideE + strideP + 1] += coes[7];
            }
        }

        if (hostId == 0)
            std::cout << BOLDGREEN << 100 << "%" << RESET << std::endl;

        double* jacobian = phaseSpaceJacobian[0][0];

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < jacobianLen; index++) {
            double sum = 0.0;
            for (int devId = 0; devId < devNums; devId++)
                sum += localJacobian[devId][index];
            jacobian[index] = sum;
        }

        MPICHECK(MPI_Allreduce(MPI_IN_PLACE, phaseSpaceJacobian[0][0], gridE * gridPphi * gridLambda, MPI_DOUBLE,
                               MPI_SUM, MPI_COMM_WORLD));

        for (int i = 0; i < gridE; i++) {
            for (int j = 0; j < gridPphi; j++) {
                for (int k = 0; k < gridLambda; k++) {

                    bool isVertex =
                        (i == 0 || i == gridE - 1) && (j == 0 || j == gridPphi - 1) && (k == 0 || k == gridLambda - 1);

                    bool isEdge = ((i == 0 || i == gridE - 1) && (j == 0 || j == gridPphi - 1)) ||
                                  ((i == 0 || i == gridE - 1) && (k == 0 || k == gridLambda - 1)) ||
                                  ((j == 0 || j == gridPphi - 1) && (k == 0 || k == gridLambda - 1));

                    bool isFace =
                        (i == 0 || i == gridE - 1 || j == 0 || j == gridPphi - 1 || k == 0 || k == gridLambda - 1);

                    if (isVertex)
                        phaseSpaceJacobian[i][j][k] *= 8;
                    else if (isEdge)
                        phaseSpaceJacobian[i][j][k] *= 4;
                    else if (isFace)
                        phaseSpaceJacobian[i][j][k] *= 2;
                }
            }
        }

        if (hostId == 0) {

            std::ofstream output;
            std::string fileName;

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPhaseSpaceJacobian.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPhaseSpaceJacobian.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPhaseSpaceJacobian.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);

            output.write(reinterpret_cast<char*>(phaseSpaceJacobian[0][0]),
                         sizeof(double) * gridE * gridPphi * gridLambda);

            output.close();

            logDone();
        }

        HostAllocator.releaseHostArrays(phaseSpaceJacobian);
    }
    template <int picType, int gridVpara, int gridVperp, int ppcPitch>
    void computePitchSpaceJacobian(std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute pitch space jacobian of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute pitch space jacobian of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute pitch space jacobian of beam particles.");
        }

        double minVpara, maxVpara, dVpara;
        double minVperp, maxVperp, dVperp;
        double Vmin, Vmax;

        if constexpr (picType == 0) {

            Vmin = IonVmin;
            Vmax = IonVmax;

        } else if constexpr (picType == 1) {

            Vmin = AlphaVmin;
            Vmax = AlphaVmax;

        } else if constexpr (picType == 2) {

            Vmin = BeamVmin;
            Vmax = BeamVmax;
        }

        minVpara = (picType == 2) ? 0.0 : -Vmax;
        maxVpara = Vmax;
        minVperp = 0.0;
        maxVperp = Vmax;

        dVpara = (maxVpara - minVpara) / (gridVpara - 1);
        dVperp = (maxVperp - minVperp) / (gridVperp - 1);

        size_t picPitch = (size_t)gridVpara * gridVperp * ppcPitch / hostNums;

        double** pitchSpaceJacobian;
        Allocator HostAllocator;
        HostAllocator.allocateHostArrays(gridVpara, gridVperp, pitchSpaceJacobian);

        const size_t jacobianLen = (size_t)gridVpara * gridVperp;
        std::vector<std::vector<double>> localJacobian(devNums, std::vector<double>(jacobianLen, 0.0));

        double Jmax, Jvmax;
        Jmax = 0.0;
        Jvmax = std::pow(Vmax, 2.0);

        using tempField = std::vector<std::vector<std::vector<double>>>;

        tempField tempJ(gridNx, std::vector<std::vector<double>>(gridNy + 2, std::vector<double>(gridNz + 2)));

        for (int i = 0; i < gridNx; i++) {
            for (int j = 0; j < gridNy; j++) {
                for (int k = 0; k < gridNz; k++) {

                    const int equilK = (NFP == 1) ? 0 : k;

                    tempJ[i][j + 1][k + 1] = J[i][j][equilK];

                    if (tempJ[i][j + 1][k + 1] > Jmax)
                        Jmax = tempJ[i][j + 1][k + 1];
                }
            }
        }

        auto fillTempGhost = [&](tempField& field) {
            for (int i = 0; i < gridNx; i++) {
                for (int k = 1; k <= gridNz; k++) {
                    field[i][0][k] = field[i][gridNy][k];
                    field[i][gridNy + 1][k] = field[i][1][k];
                }

                for (int j = 0; j < gridNy + 2; j++) {
                    field[i][j][0] = field[i][j][gridNz];
                    field[i][j][gridNz + 1] = field[i][j][1];
                }
            }
        };

        fillTempGhost(tempJ);

        auto interp3d = [&](const tempField& field, double x, double y, double z) {
            double li = (x - x0) / gridDx;
            double lj = (y - y0 + 0.5 * gridDy) / gridDy;
            double lk = (z - z0 + 0.5 * gridDz) / gridDz;
            int i = std::floor(li);
            int j = std::floor(lj);
            int k = std::floor(lk);
            double dx = li - i;
            double dy = lj - j;
            double dz = lk - k;

            double coes[8] = {};
            double cx[8] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
            double sx[8] = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
            double cy[8] = {1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0};
            double sy[8] = {-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0};
            double cz[8] = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
            double sz[8] = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

            double result = 0.0;

            for (int index = 0; index < 8; index++)
                coes[index] =
                    (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy) * (cz[index] + sz[index] * dz);

            result = field[i][j][k] * coes[0] + field[i][j + 1][k] * coes[1] + field[i + 1][j][k] * coes[2] +
                     field[i + 1][j + 1][k] * coes[3] + field[i][j][k + 1] * coes[4] +
                     field[i][j + 1][k + 1] * coes[5] + field[i + 1][j][k + 1] * coes[6] +
                     field[i + 1][j + 1][k + 1] * coes[7];

            return result;
        };

        std::vector<Rand01> xrand(devNums);
        std::vector<Rand01> yrand(devNums);
        std::vector<Rand01> zrand(devNums);
        std::vector<Rand01> Jrand(devNums);

        std::vector<Rand01> vrand(devNums);
        std::vector<Rand01> vprand(devNums);
        std::vector<Rand01> Jvrand(devNums);

        double cx[4] = {1.0, 0.0, 1.0, 0.0};
        double sx[4] = {-1.0, 1.0, -1.0, 1.0};
        double cy[4] = {1.0, 1.0, 0.0, 0.0};
        double sy[4] = {-1.0, -1.0, 1.0, 1.0};

#pragma omp parallel for num_threads(devNums)
        for (int devId = 0; devId < devNums; devId++) {

            auto& local = localJacobian[devId];
            const size_t picNums = picPitch / devNums;

            for (size_t picId = 0; picId < picNums; picId++) {

                if (hostId == 0)
                    if (devId == 0)
                        if (picId % (picNums / 4) == 0)
                            std::cout << BOLDGREEN << 100 * picId / picNums << "%" << RESET << std::endl;

                int i, j;
                double li, lj;
                double dx, dy;
                double J;
                double v, Jv;
                double x, y, z;
                double pitch, vpara, vperp;
                double coes[4];

                do {
                    x = x0 + (x1 - x0) * xrand[devId]();
                    y = y0 + (y1 - y0) * yrand[devId]();
                    z = z0 + ((NFP == 1) ? gridDz : (z1 - z0)) * zrand[devId]();
                    J = interp3d(tempJ, x, y, z);
                } while (Jrand[devId]() >= J / Jmax);

                do {
                    v = Vmax * vrand[devId]();
                    Jv = std::pow(v, 2.0);
                } while (v <= Vmin || Jvrand[devId]() >= Jv / Jvmax);

                if constexpr (picType == 2)
                    pitch = vprand[devId]();
                else
                    pitch = 2.0 * vprand[devId]() - 1.0;

                vpara = v * pitch;
                vperp = v * std::sqrt(1.0 - std::pow(pitch, 2.0));

                li = (vpara - minVpara) / dVpara;
                lj = (vperp - minVperp) / dVperp;

                i = std::floor(li);
                j = std::floor(lj);

                dx = li - i;
                dy = lj - j;

                if (i == gridVpara - 1) {
                    i--;
                    dx = 1;
                }
                if (j == gridVperp - 1) {
                    j--;
                    dy = 1;
                }

                for (int index = 0; index < 4; index++)
                    coes[index] = (cx[index] + sx[index] * dx) * (cy[index] + sy[index] * dy);

                const size_t strideV = gridVperp;
                const size_t index = (size_t)i * strideV + j;

                local[index] += coes[0];
                local[index + strideV] += coes[1];
                local[index + 1] += coes[2];
                local[index + strideV + 1] += coes[3];
            }
        }

        if (hostId == 0)
            std::cout << BOLDGREEN << 100 << "%" << RESET << std::endl;

        double* jacobian = pitchSpaceJacobian[0];

#pragma omp parallel for num_threads(devNums)
        for (size_t index = 0; index < jacobianLen; index++) {
            double sum = 0.0;
            for (int devId = 0; devId < devNums; devId++)
                sum += localJacobian[devId][index];
            jacobian[index] = sum;
        }

        MPICHECK(MPI_Allreduce(MPI_IN_PLACE, pitchSpaceJacobian[0], gridVpara * gridVperp, MPI_DOUBLE, MPI_SUM,
                               MPI_COMM_WORLD));

        for (int i = 0; i < gridVpara; i++) {
            for (int j = 0; j < gridVperp; j++) {

                bool isCorner = (i == 0 || i == gridVpara - 1) && (j == 0 || j == gridVperp - 1);

                bool isEdge = (i == 0 || i == gridVpara - 1 || j == 0 || j == gridVperp - 1);

                if (isCorner)
                    pitchSpaceJacobian[i][j] *= 4;
                else if (isEdge)
                    pitchSpaceJacobian[i][j] *= 2;
            }
        }

        if (hostId == 0) {

            std::ofstream output;
            std::string fileName;

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPitchSpaceJacobian.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPitchSpaceJacobian.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPitchSpaceJacobian.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);

            output.write(reinterpret_cast<char*>(pitchSpaceJacobian[0]), sizeof(double) * gridVpara * gridVperp);

            output.close();

            logDone();
        }

        HostAllocator.releaseHostArrays(pitchSpaceJacobian);
    }
    template <int picType>
    void loadPhaseSpaceMapping(std::string file) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Load phase space mapping of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Load phase space mapping of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Load phase space mapping of beam particles.");
        }

        std::ifstream input;
        input.open(file, std::ios::in | std::ios::binary);

        input.seekg(0, std::ios::end);
        std::streamsize size = input.tellg();
        input.seekg(0, std::ios::beg);
        int picPhase = size / 28;

        std::vector<int> ids(picPhase);
        std::vector<double> rhos(picPhase);
        std::vector<double> vparas(picPhase);
        std::vector<double> mus(picPhase);

        input.read(reinterpret_cast<char*>(ids.data()), picPhase * sizeof(int));
        input.read(reinterpret_cast<char*>(rhos.data()), picPhase * sizeof(double));
        input.read(reinterpret_cast<char*>(vparas.data()), picPhase * sizeof(double));
        input.read(reinterpret_cast<char*>(mus.data()), picPhase * sizeof(double));
        input.close();

        Allocator HostDeviceAllocator;
        picReal** h_picPhaseMap;
        picReal** d_picPhaseMap;

        if constexpr (picType == 0) {
            HostDeviceAllocator.allocateHostArrays(devNums, (size_t)picPhase * 13, h_IonPhaseSpaceMapping);
            HostDeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picPhase * 13, d_IonPhaseSpaceMapping);
            h_picPhaseMap = h_IonPhaseSpaceMapping;
            d_picPhaseMap = d_IonPhaseSpaceMapping;
        } else if constexpr (picType == 1) {
            HostDeviceAllocator.allocateHostArrays(devNums, (size_t)picPhase * 13, h_AlphaPhaseSpaceMapping);
            HostDeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picPhase * 13, d_AlphaPhaseSpaceMapping);
            h_picPhaseMap = h_AlphaPhaseSpaceMapping;
            d_picPhaseMap = d_AlphaPhaseSpaceMapping;
        } else if constexpr (picType == 2) {
            HostDeviceAllocator.allocateHostArrays(devNums, (size_t)picPhase * 13, h_BeamPhaseSpaceMapping);
            HostDeviceAllocator.allocateDeviceArrays(localId, devNums, (size_t)picPhase * 13, d_BeamPhaseSpaceMapping);
            h_picPhaseMap = h_BeamPhaseSpaceMapping;
            d_picPhaseMap = d_BeamPhaseSpaceMapping;
        }

        const picReal initialTheta = -PI + ((gridNy / 2) - 0.5) * picGridDy;

        for (int i = 0; i < devNums; i++) {
            for (int picId = 0; picId < picPhase; picId++) {

                // orbit = 0.5 : pad
                // orbit = 1.5 : loss
                // orbit = 2.5 : para
                // orbit = 3.5 : anti
                // orbit = 4.5 : trapped
                // orbit = 5.5 : unknown

                // orbit x y vp mu dtheta dphiTotal dphiVpara dT bounce E Pphi Lambda

                if (ids[picId] == 20251106)
                    h_picPhaseMap[i][picId * 13 + 0] = 0.5;
                else
                    h_picPhaseMap[i][picId * 13 + 0] = 5.5;

                h_picPhaseMap[i][picId * 13 + 1] = rhos[picId];
                h_picPhaseMap[i][picId * 13 + 2] = initialTheta;
                h_picPhaseMap[i][picId * 13 + 3] = vparas[picId];
                h_picPhaseMap[i][picId * 13 + 4] = mus[picId];
                h_picPhaseMap[i][picId * 13 + 9] = 0.5;
            }
        }

        for (int i = 0; i < devNums; i++) {

            CUDACHECK(cudaSetDevice(localId * devNums + i));
            HostDeviceAllocator.hostToDevice((size_t)picPhase * 13, 0, (size_t)i * picPhase * 13, d_picPhaseMap[i],
                                             h_picPhaseMap[0]);
        }

        if (hostId == 0) {
            logDone();
        }
    }
    template <int picType>
    void computePhaseSpaceOrbit(std::string file, std::string initialDir) {

        if (hostId == 0) {

            if constexpr (picType == 0)
                logStart("Compute phase space orbit frequency of thermal ions.");
            else if constexpr (picType == 1)
                logStart("Compute phase space orbit frequency of alpha particles.");
            else if constexpr (picType == 2)
                logStart("Compute phase space orbit frequency of beam particles.");
        }

        std::ifstream input;
        input.open(file, std::ios::in | std::ios::binary);

        input.seekg(0, std::ios::end);
        std::streamsize size = input.tellg();
        input.seekg(0, std::ios::beg);
        int picPhase = size / 28;

        std::vector<int> ids(picPhase);
        input.read(reinterpret_cast<char*>(ids.data()), picPhase * sizeof(int));
        input.close();

        std::vector<double> phaseSpaceFrequency(picPhase * 9);

        picReal** h_picPhaseMap;
        if constexpr (picType == 0)
            h_picPhaseMap = h_IonPhaseSpaceMapping;
        else if constexpr (picType == 1)
            h_picPhaseMap = h_AlphaPhaseSpaceMapping;
        else if constexpr (picType == 2)
            h_picPhaseMap = h_BeamPhaseSpaceMapping;

        for (int picId = 0; picId < picPhase; picId++) {

            // orbit x y vp mu dtheta dphiTotal dphiVpara dT bounce E Pphi Lambda

            phaseSpaceFrequency[picId * 9 + 0] = ids[picId];
            phaseSpaceFrequency[picId * 9 + 1] = h_picPhaseMap[0][picId * 13 + 0];
            phaseSpaceFrequency[picId * 9 + 2] = h_picPhaseMap[0][picId * 13 + 5];
            phaseSpaceFrequency[picId * 9 + 3] = h_picPhaseMap[0][picId * 13 + 6];
            phaseSpaceFrequency[picId * 9 + 4] = h_picPhaseMap[0][picId * 13 + 7];
            phaseSpaceFrequency[picId * 9 + 5] = h_picPhaseMap[0][picId * 13 + 8];
            phaseSpaceFrequency[picId * 9 + 6] = h_picPhaseMap[0][picId * 13 + 10];
            phaseSpaceFrequency[picId * 9 + 7] = h_picPhaseMap[0][picId * 13 + 11];
            phaseSpaceFrequency[picId * 9 + 8] = h_picPhaseMap[0][picId * 13 + 12];
        }

        Allocator HostDeviceAllocator;
        if constexpr (picType == 0) {
            HostDeviceAllocator.releaseHostArrays(h_IonPhaseSpaceMapping);
            HostDeviceAllocator.releaseDeviceArrays(localId, devNums, d_IonPhaseSpaceMapping);
        } else if constexpr (picType == 1) {
            HostDeviceAllocator.releaseHostArrays(h_AlphaPhaseSpaceMapping);
            HostDeviceAllocator.releaseDeviceArrays(localId, devNums, d_AlphaPhaseSpaceMapping);
        } else if constexpr (picType == 2) {
            HostDeviceAllocator.releaseHostArrays(h_BeamPhaseSpaceMapping);
            HostDeviceAllocator.releaseDeviceArrays(localId, devNums, d_BeamPhaseSpaceMapping);
        }

        if (hostId == 0) {

            std::ofstream output;
            std::string fileName;

            if constexpr (picType == 0)
                fileName = initialDir + "/IonPhaseSpaceOrbit.bin";
            else if constexpr (picType == 1)
                fileName = initialDir + "/AlphaPhaseSpaceOrbit.bin";
            else if constexpr (picType == 2)
                fileName = initialDir + "/BeamPhaseSpaceOrbit.bin";

            output.open(fileName.c_str(), std::ios::out | std::ios::binary);
            output.write(reinterpret_cast<char*>(phaseSpaceFrequency.data()), sizeof(double) * picPhase * 9);
            output.close();

            logDone();
        }
    }
};
