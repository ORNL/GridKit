/**
 * @file Cmpldwg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CMPLDWG load model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDWG/CmpldwgData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cmpldwg`.
    enum class CmpldwgInternalVariables : size_t
    {
      OMEGA_A, ///< \f$\omega_\mathrm{A}\f$ Motor A speed deviation
      EPR_A,   ///< \f$E'_{r,\mathrm{A}}\f$ Motor A transient voltage, real component
      EPI_A,   ///< \f$E'_{i,\mathrm{A}}\f$ Motor A transient voltage, imaginary component
      EPPR_A,  ///< \f$E''_{r,\mathrm{A}}\f$ Motor A sub-transient voltage, real component
      EPPI_A,  ///< \f$E''_{i,\mathrm{A}}\f$ Motor A sub-transient voltage, imaginary component
      VF_A,    ///< \f$V_\mathrm{fA}\f$ Motor A filtered voltage
      TEMP_A,  ///< \f$\theta_\mathrm{A}\f$ Motor A temperature
      OMEGA_B, ///< \f$\omega_\mathrm{B}\f$ Motor B speed deviation
      EPR_B,   ///< \f$E'_{r,\mathrm{B}}\f$ Motor B transient voltage, real component
      EPI_B,   ///< \f$E'_{i,\mathrm{B}}\f$ Motor B transient voltage, imaginary component
      EPPR_B,  ///< \f$E''_{r,\mathrm{B}}\f$ Motor B sub-transient voltage, real component
      EPPI_B,  ///< \f$E''_{i,\mathrm{B}}\f$ Motor B sub-transient voltage, imaginary component
      VF_B,    ///< \f$V_\mathrm{fB}\f$ Motor B filtered voltage
      TEMP_B,  ///< \f$\theta_\mathrm{B}\f$ Motor B temperature
      OMEGA_C, ///< \f$\omega_\mathrm{C}\f$ Motor C speed deviation
      EPR_C,   ///< \f$E'_{r,\mathrm{C}}\f$ Motor C transient voltage, real component
      EPI_C,   ///< \f$E'_{i,\mathrm{C}}\f$ Motor C transient voltage, imaginary component
      EPPR_C,  ///< \f$E''_{r,\mathrm{C}}\f$ Motor C sub-transient voltage, real component
      EPPI_C,  ///< \f$E''_{i,\mathrm{C}}\f$ Motor C sub-transient voltage, imaginary component
      VF_C,    ///< \f$V_\mathrm{fC}\f$ Motor C filtered voltage
      TEMP_C,  ///< \f$\theta_\mathrm{C}\f$ Motor C temperature
      OMEGA_D, ///< \f$\omega_\mathrm{D}\f$ Motor D speed deviation
      EPR_D,   ///< \f$E'_{r,\mathrm{D}}\f$ Motor D transient voltage, real component
      EPI_D,   ///< \f$E'_{i,\mathrm{D}}\f$ Motor D transient voltage, imaginary component
      EPPR_D,  ///< \f$E''_{r,\mathrm{D}}\f$ Motor D sub-transient voltage, real component
      EPPI_D,  ///< \f$E''_{i,\mathrm{D}}\f$ Motor D sub-transient voltage, imaginary component
      VF_D,    ///< \f$V_\mathrm{fD}\f$ Motor D filtered voltage
      TEMP_D,  ///< \f$\theta_\mathrm{D}\f$ Motor D temperature
      FF,      ///< \f$f_\Delta\f$ Filtered frequency deviation
      GEL,     ///< \f$G_\mathrm{el}\f$ Electronic load conductance
      GS,      ///< \f$G_\mathrm{s}\f$ Static load conductance
      BS,      ///< \f$B_\mathrm{s}\f$ Static load susceptance
      FDG,     ///< \f$F_\mathrm{dg}\f$ Connected fraction of the generation
      VLR,     ///< \f$V_{\mathrm{L},r}\f$ Load bus voltage, real component
      VLI,     ///< \f$V_{\mathrm{L},i}\f$ Load bus voltage, imaginary component
    };

    /// External variables of a `Cmpldwg`.
    enum class CmpldwgExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,   ///< \f$V_r\f$ Terminal voltage, real component
      VI,   ///< \f$V_i\f$ Terminal voltage, imaginary component
    };

    /// Coupling terms of a `Cmpldwg`.
    enum class CmpldwgCouplingTerms : size_t
    {
      IR, ///< \f$I_r\f$ Current into the bus, real component (system base)
      II, ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
    };

    /**
     * @brief CMPLDWG is the WECC composite load with distributed generation.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cmpldwg : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::va_system_base_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::in_service_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename CmpldwgData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Cmpldwg, CmpldwgData>;

      static constexpr auto OMEGA_A = static_cast<size_t>(CmpldwgInternalVariables::OMEGA_A);
      static constexpr auto EPR_A   = static_cast<size_t>(CmpldwgInternalVariables::EPR_A);
      static constexpr auto EPI_A   = static_cast<size_t>(CmpldwgInternalVariables::EPI_A);
      static constexpr auto EPPR_A  = static_cast<size_t>(CmpldwgInternalVariables::EPPR_A);
      static constexpr auto EPPI_A  = static_cast<size_t>(CmpldwgInternalVariables::EPPI_A);
      static constexpr auto VF_A    = static_cast<size_t>(CmpldwgInternalVariables::VF_A);
      static constexpr auto TEMP_A  = static_cast<size_t>(CmpldwgInternalVariables::TEMP_A);
      static constexpr auto OMEGA_B = static_cast<size_t>(CmpldwgInternalVariables::OMEGA_B);
      static constexpr auto EPR_B   = static_cast<size_t>(CmpldwgInternalVariables::EPR_B);
      static constexpr auto EPI_B   = static_cast<size_t>(CmpldwgInternalVariables::EPI_B);
      static constexpr auto EPPR_B  = static_cast<size_t>(CmpldwgInternalVariables::EPPR_B);
      static constexpr auto EPPI_B  = static_cast<size_t>(CmpldwgInternalVariables::EPPI_B);
      static constexpr auto VF_B    = static_cast<size_t>(CmpldwgInternalVariables::VF_B);
      static constexpr auto TEMP_B  = static_cast<size_t>(CmpldwgInternalVariables::TEMP_B);
      static constexpr auto OMEGA_C = static_cast<size_t>(CmpldwgInternalVariables::OMEGA_C);
      static constexpr auto EPR_C   = static_cast<size_t>(CmpldwgInternalVariables::EPR_C);
      static constexpr auto EPI_C   = static_cast<size_t>(CmpldwgInternalVariables::EPI_C);
      static constexpr auto EPPR_C  = static_cast<size_t>(CmpldwgInternalVariables::EPPR_C);
      static constexpr auto EPPI_C  = static_cast<size_t>(CmpldwgInternalVariables::EPPI_C);
      static constexpr auto VF_C    = static_cast<size_t>(CmpldwgInternalVariables::VF_C);
      static constexpr auto TEMP_C  = static_cast<size_t>(CmpldwgInternalVariables::TEMP_C);
      static constexpr auto OMEGA_D = static_cast<size_t>(CmpldwgInternalVariables::OMEGA_D);
      static constexpr auto EPR_D   = static_cast<size_t>(CmpldwgInternalVariables::EPR_D);
      static constexpr auto EPI_D   = static_cast<size_t>(CmpldwgInternalVariables::EPI_D);
      static constexpr auto EPPR_D  = static_cast<size_t>(CmpldwgInternalVariables::EPPR_D);
      static constexpr auto EPPI_D  = static_cast<size_t>(CmpldwgInternalVariables::EPPI_D);
      static constexpr auto VF_D    = static_cast<size_t>(CmpldwgInternalVariables::VF_D);
      static constexpr auto TEMP_D  = static_cast<size_t>(CmpldwgInternalVariables::TEMP_D);
      static constexpr auto FF      = static_cast<size_t>(CmpldwgInternalVariables::FF);
      static constexpr auto GEL     = static_cast<size_t>(CmpldwgInternalVariables::GEL);
      static constexpr auto GS      = static_cast<size_t>(CmpldwgInternalVariables::GS);
      static constexpr auto BS      = static_cast<size_t>(CmpldwgInternalVariables::BS);
      static constexpr auto FDG     = static_cast<size_t>(CmpldwgInternalVariables::FDG);
      static constexpr auto VLR     = static_cast<size_t>(CmpldwgInternalVariables::VLR);
      static constexpr auto VLI     = static_cast<size_t>(CmpldwgInternalVariables::VLI);

      static constexpr auto FREQ = static_cast<size_t>(CmpldwgExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(CmpldwgExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(CmpldwgExternalVariables::VI);

      static constexpr auto IR = static_cast<size_t>(CmpldwgCouplingTerms::IR);
      static constexpr auto II = static_cast<size_t>(CmpldwgCouplingTerms::II);

      /// Number of motors and of the variables of each
      static constexpr size_t MOTORS     = 4;
      static constexpr size_t MOTOR_SIZE = OMEGA_B - OMEGA_A;

      /// Constants of the single-phase motor
      static constexpr RealT KP2  = static_cast<RealT>(12.0);
      static constexpr RealT NP2  = static_cast<RealT>(3.2);
      static constexpr RealT KQ1  = static_cast<RealT>(6.0);
      static constexpr RealT NQ1  = static_cast<RealT>(2.0);
      static constexpr RealT KQ2  = static_cast<RealT>(11.0);
      static constexpr RealT NQ2  = static_cast<RealT>(2.5);
      static constexpr RealT KPF  = static_cast<RealT>(1.0);
      static constexpr RealT KQF  = static_cast<RealT>(-3.3);
      static constexpr RealT VBRK = static_cast<RealT>(0.86);

      /// Time constants of the frequency filter, the load admittances, and the generation
      static constexpr RealT TF  = static_cast<RealT>(5.0e-2);
      static constexpr RealT TG  = static_cast<RealT>(1.0e-3);
      static constexpr RealT TDG = static_cast<RealT>(1.0e-3);

      /// Lowest voltages of the load admittances and of the generation
      static constexpr RealT VLO    = static_cast<RealT>(0.1);
      static constexpr RealT VT_MIN = static_cast<RealT>(1.0e-2);

    public:
      static constexpr const auto& manifest = CMPLDWG_MANIFEST;

      explicit Cmpldwg(const ModelDataT& data);
      ~Cmpldwg() override;

      int  allocate() override final;
      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setIndices() override final;
      void gather() override final;
      void scatter() override final;
      int  evaluateResidual() override final;
      int  evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final;

      BusPortsT& getBusPorts()
      {
        return bus_ports_;
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f);

      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       h);

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParameters();

      /// Active power of the generation on the load base
      ScalarT generationPower() const;

      __attribute__((always_inline)) inline ScalarT magnitude(ScalarT vr, ScalarT vi) const;
      __attribute__((always_inline)) inline ScalarT power(ScalarT x, RealT exponent) const;
      __attribute__((always_inline)) inline ScalarT runningPower(ScalarT vf, ScalarT ff, size_t k) const;
      __attribute__((always_inline)) inline ScalarT runningReactive(ScalarT vf, ScalarT ff, size_t k) const;
      __attribute__((always_inline)) inline ScalarT motorConductance(ScalarT vf, ScalarT ff, size_t k) const;
      __attribute__((always_inline)) inline ScalarT motorSusceptance(ScalarT vf, ScalarT ff, size_t k) const;
      __attribute__((always_inline)) inline ScalarT connected(ScalarT vf, ScalarT temp, size_t k) const;
      __attribute__((always_inline)) inline ScalarT heating(ScalarT vf, ScalarT gm, ScalarT bm, size_t k) const;
      __attribute__((always_inline)) inline ScalarT motorReal(const ScalarT* y, ScalarT g, ScalarT b, size_t k) const;
      __attribute__((always_inline)) inline ScalarT motorImag(const ScalarT* y, ScalarT g, ScalarT b, size_t k) const;
      __attribute__((always_inline)) inline ScalarT torque(ScalarT omega, size_t k) const;
      __attribute__((always_inline)) inline ScalarT electronicShape(ScalarT vl) const;
      __attribute__((always_inline)) inline ScalarT activeShape(ScalarT vl, ScalarT freq) const;
      __attribute__((always_inline)) inline ScalarT reactiveShape(ScalarT vl, ScalarT freq) const;
      __attribute__((always_inline)) inline ScalarT connectedFraction(ScalarT vl, ScalarT freq) const;
      __attribute__((always_inline)) inline ScalarT generationConductance(ScalarT vl, ScalarT fdg) const;
      __attribute__((always_inline)) inline ScalarT feederReal(const ScalarT* y, ScalarT gdg, ScalarT motors) const;
      __attribute__((always_inline)) inline ScalarT feederImag(const ScalarT* y, ScalarT gdg, ScalarT motors) const;

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
      RealT speed_a_{ZERO<RealT>};
      RealT speed_b_{ZERO<RealT>};
      RealT speed_c_{ZERO<RealT>};
      RealT speed_d_{ZERO<RealT>};
      RealT bf_{ZERO<RealT>};
      RealT pdg_{ZERO<RealT>};
      RealT qdg_{ZERO<RealT>};
      RealT Mbase_{ZERO<RealT>};
      RealT Bss_{ZERO<RealT>};
      RealT Rfdr_{static_cast<RealT>(0.04)};
      RealT Xfdr_{static_cast<RealT>(0.04)};
      RealT Fb_{static_cast<RealT>(0.75)};
      RealT Xxf_{static_cast<RealT>(0.08)};
      RealT Tfixhs_{ONE<RealT>};
      RealT Tfixls_{ONE<RealT>};
      IdxT  LTC_{0};
      RealT Tmin_{static_cast<RealT>(0.9)};
      RealT Tmax_{static_cast<RealT>(1.1)};
      RealT step_{static_cast<RealT>(0.00625)};
      RealT Vmin_{static_cast<RealT>(1.025)};
      RealT Vmax_{static_cast<RealT>(1.04)};
      RealT FmA_{static_cast<RealT>(0.2)};
      RealT FmB_{static_cast<RealT>(0.1)};
      RealT FmC_{static_cast<RealT>(0.1)};
      RealT FmD_{static_cast<RealT>(0.2)};
      RealT Fel_{static_cast<RealT>(0.15)};
      RealT PFel_{ONE<RealT>};
      RealT Vd1_{static_cast<RealT>(0.7)};
      RealT Vd2_{static_cast<RealT>(0.5)};
      RealT frcel_{ONE<RealT>};
      RealT PFs_{static_cast<RealT>(-0.998)};
      RealT P1e_{static_cast<RealT>(2.0)};
      RealT P1c_{static_cast<RealT>(0.4)};
      RealT P2e_{ONE<RealT>};
      RealT P2c_{static_cast<RealT>(0.6)};
      RealT Pfrq_{ZERO<RealT>};
      RealT Q1e_{static_cast<RealT>(2.0)};
      RealT Q1c_{static_cast<RealT>(-0.5)};
      RealT Q2e_{ONE<RealT>};
      RealT Q2c_{static_cast<RealT>(1.5)};
      RealT Qfrq_{static_cast<RealT>(-1.0)};
      IdxT  Mtypa_{3};
      IdxT  Mtypb_{3};
      IdxT  Mtypc_{3};
      IdxT  Mtypd_{1};
      RealT LFma_{static_cast<RealT>(0.75)};
      RealT Rsa_CompPFa_{static_cast<RealT>(0.04)};
      RealT Lsa_Vstalla_{static_cast<RealT>(1.8)};
      RealT Lpa_Rstalla_{static_cast<RealT>(0.12)};
      RealT Lppa_Xstalla_{static_cast<RealT>(0.104)};
      RealT Tpoa_Tstalla_{static_cast<RealT>(0.095)};
      RealT Tppoa_Frsta_{static_cast<RealT>(0.0021)};
      RealT Ha_Vrsta_{static_cast<RealT>(0.1)};
      RealT Etrqa_Trsta_{ZERO<RealT>};
      RealT Vtr1a_Fuvra_{ZERO<RealT>};
      RealT Ttr1a_Vtr1a_{ZERO<RealT>};
      RealT Ftr1a_TTr1a_{ZERO<RealT>};
      RealT Vrc1a_Vtr2a_{ZERO<RealT>};
      RealT Trc1a_Ttr2a_{ZERO<RealT>};
      RealT Vtr2a_Vc1offa_{ZERO<RealT>};
      RealT Ttr2a_Vc2offa_{ZERO<RealT>};
      RealT Ftr2a_Vc1ona_{ZERO<RealT>};
      RealT Vrc2a_Vc2ona_{ZERO<RealT>};
      RealT Trc2a_Ttha_{ZERO<RealT>};
      RealT Th1ta_{static_cast<RealT>(0.7)};
      RealT Th2ta_{static_cast<RealT>(1.9)};
      RealT Tva_{static_cast<RealT>(0.025)};
      RealT LFmb_{static_cast<RealT>(0.75)};
      RealT Rsb_CompPFb_{static_cast<RealT>(0.03)};
      RealT Lsb_Vstallb_{static_cast<RealT>(1.8)};
      RealT Lpb_Rstallb_{static_cast<RealT>(0.19)};
      RealT Lppb_Xstallb_{static_cast<RealT>(0.14)};
      RealT Tpob_Tstallb_{static_cast<RealT>(0.2)};
      RealT Tppob_Frstb_{static_cast<RealT>(0.0026)};
      RealT Hb_Vrstb_{static_cast<RealT>(0.5)};
      RealT Etrqb_Trstb_{static_cast<RealT>(2.0)};
      RealT Vtr1b_Fuvrb_{ZERO<RealT>};
      RealT Ttr1b_Vtr1b_{ZERO<RealT>};
      RealT Ftr1b_TTr1b_{ZERO<RealT>};
      RealT Vrc1b_Vtr2b_{ZERO<RealT>};
      RealT Trc1b_Ttr2b_{ZERO<RealT>};
      RealT Vtr2b_Vc1offb_{ZERO<RealT>};
      RealT Ttr2b_Vc2offb_{ZERO<RealT>};
      RealT Ftr2b_Vc1onb_{ZERO<RealT>};
      RealT Vrc2b_Vc2onb_{ZERO<RealT>};
      RealT Trc2b_Tthb_{ZERO<RealT>};
      RealT Th1tb_{static_cast<RealT>(0.7)};
      RealT Th2tb_{static_cast<RealT>(1.9)};
      RealT Tvb_{static_cast<RealT>(0.025)};
      RealT LFmc_{static_cast<RealT>(0.75)};
      RealT Rsc_CompPFc_{static_cast<RealT>(0.03)};
      RealT Lsc_Vstallc_{static_cast<RealT>(1.8)};
      RealT Lpc_Rstallc_{static_cast<RealT>(0.19)};
      RealT Lppc_Xstallc_{static_cast<RealT>(0.14)};
      RealT Tpoc_Tstallc_{static_cast<RealT>(0.2)};
      RealT Tppoc_Frstc_{static_cast<RealT>(0.0026)};
      RealT Hc_Vrstc_{static_cast<RealT>(0.1)};
      RealT Etrqc_Trstc_{static_cast<RealT>(2.0)};
      RealT Vtr1c_Fuvrc_{ZERO<RealT>};
      RealT Ttr1c_Vtr1c_{ZERO<RealT>};
      RealT Ftr1c_TTr1c_{ZERO<RealT>};
      RealT Vrc1c_Vtr2c_{ZERO<RealT>};
      RealT Trc1c_Ttr2c_{ZERO<RealT>};
      RealT Vtr2c_Vc1offc_{ZERO<RealT>};
      RealT Ttr2c_Vc2offc_{ZERO<RealT>};
      RealT Ftr2c_Vc1onc_{ZERO<RealT>};
      RealT Vrc2c_Vc2onc_{ZERO<RealT>};
      RealT Trc2c_Tthc_{ZERO<RealT>};
      RealT Th1tc_{static_cast<RealT>(0.7)};
      RealT Th2tc_{static_cast<RealT>(1.9)};
      RealT Tvc_{static_cast<RealT>(0.025)};
      RealT LFmd_{ONE<RealT>};
      RealT Rsd_CompPFd_{static_cast<RealT>(0.98)};
      RealT Lsd_Vstalld_{static_cast<RealT>(0.45)};
      RealT Lpd_Rstalld_{static_cast<RealT>(0.1)};
      RealT Lppd_Xstalld_{static_cast<RealT>(0.1)};
      RealT Tpod_Tstalld_{static_cast<RealT>(9999.0)};
      RealT Tppod_Frstd_{static_cast<RealT>(0.2)};
      RealT Hd_Vrstd_{static_cast<RealT>(0.95)};
      RealT Etrqd_Trstd_{static_cast<RealT>(0.3)};
      RealT Vtr1d_Fuvrd_{ZERO<RealT>};
      RealT Ttr1d_Vtr1d_{ZERO<RealT>};
      RealT Ftr1d_TTr1d_{ZERO<RealT>};
      RealT Vrc1d_Vtr2d_{ZERO<RealT>};
      RealT Trc1d_Ttr2d_{ZERO<RealT>};
      RealT Vtr2d_Vc1offd_{static_cast<RealT>(0.5)};
      RealT Ttr2d_Vc2offd_{static_cast<RealT>(0.4)};
      RealT Ftr2d_Vc1ond_{static_cast<RealT>(0.5)};
      RealT Vrc2d_Vc2ond_{static_cast<RealT>(0.4)};
      RealT Trc2d_Tthd_{static_cast<RealT>(15.0)};
      RealT Th1td_{static_cast<RealT>(0.7)};
      RealT Th2td_{static_cast<RealT>(1.9)};
      RealT Tvd_{static_cast<RealT>(0.025)};
      IdxT  DGtype_{1};
      IdxT  pflgdg_{0};
      RealT Pgdg_{ZERO<RealT>};
      RealT Pfdg_{ONE<RealT>};
      RealT Imax_{static_cast<RealT>(1.2)};
      RealT Vt0_{static_cast<RealT>(0.88)};
      RealT Vt1_{static_cast<RealT>(0.9)};
      RealT Vt2_{static_cast<RealT>(1.1)};
      RealT Vt3_{static_cast<RealT>(1.2)};
      RealT Vrec_{ONE<RealT>};
      RealT ft0_{static_cast<RealT>(59.5)};
      RealT ft1_{static_cast<RealT>(59.7)};
      RealT ft2_{static_cast<RealT>(60.3)};
      RealT ft3_{static_cast<RealT>(60.5)};
      RealT frec_{ONE<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT P3_{ZERO<RealT>};
      RealT Q3_{ZERO<RealT>};
      RealT Fst_{ZERO<RealT>};
      RealT Kel_{ZERO<RealT>};
      RealT Kst_{ZERO<RealT>};
      RealT Xt_{ZERO<RealT>};
      RealT W0_{ZERO<RealT>};
      RealT Kt_{ONE<RealT>};
      RealT Kts_{ONE<RealT>};
      RealT Ktx_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};
      RealT Bf2_{ZERO<RealT>};
      RealT Rf_{ZERO<RealT>};
      RealT Xf_{ZERO<RealT>};
      RealT Pel0_{ZERO<RealT>};
      RealT Pst_{ZERO<RealT>};
      RealT Qst_{ZERO<RealT>};
      RealT Pdg_{ZERO<RealT>};
      RealT Kdg_{ZERO<RealT>};
      RealT Wt0_{ZERO<RealT>};
      RealT Wt1_{ZERO<RealT>};
      RealT Wt2_{ZERO<RealT>};
      RealT Wt3_{ZERO<RealT>};

      /// Constants of the motors, A to D
      std::array<RealT, MOTORS> M3_{};
      std::array<RealT, MOTORS> M1_{};
      std::array<RealT, MOTORS> LF_{};
      std::array<RealT, MOTORS> Fm_{};
      std::array<RealT, MOTORS> Ra_{};
      std::array<RealT, MOTORS> Xs_{};
      std::array<RealT, MOTORS> dXs_{};
      std::array<RealT, MOTORS> dXp_{};
      std::array<RealT, MOTORS> Tpo_{};
      std::array<RealT, MOTORS> Tk_{};
      std::array<RealT, MOTORS> Gz_{};
      std::array<RealT, MOTORS> Bz_{};
      std::array<RealT, MOTORS> Hm_{};
      std::array<RealT, MOTORS> Etrq_{};
      std::array<RealT, MOTORS> Gst_{};
      std::array<RealT, MOTORS> Bst_{};
      std::array<RealT, MOTORS> Rst_{};
      std::array<RealT, MOTORS> Kq_{};
      std::array<RealT, MOTORS> Vc1_{};
      std::array<RealT, MOTORS> Vc2_{};
      std::array<RealT, MOTORS> Th1_{};
      std::array<RealT, MOTORS> Th2_{};
      std::array<RealT, MOTORS> Tth_{};
      std::array<RealT, MOTORS> Po_{};
      std::array<RealT, MOTORS> Qo_{};
      std::array<RealT, MOTORS> Tload_{};
      std::array<RealT, MOTORS> W_{};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
