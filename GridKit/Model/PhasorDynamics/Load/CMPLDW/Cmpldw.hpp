/**
 * @file Cmpldw.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CMPLDW load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDW/CmpldwData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cmpldw`.
    enum class CmpldwInternalVariables : size_t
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
      VSR,     ///< \f$V_{\mathrm{s},r}\f$ Low-side bus voltage, real component
      VSI,     ///< \f$V_{\mathrm{s},i}\f$ Low-side bus voltage, imaginary component
      VLR,     ///< \f$V_{\mathrm{L},r}\f$ Load bus voltage, real component
      VLI,     ///< \f$V_{\mathrm{L},i}\f$ Load bus voltage, imaginary component
      IFR,     ///< \f$I_{\mathrm{f},r}\f$ Feeder current, real component
      IFI,     ///< \f$I_{\mathrm{f},i}\f$ Feeder current, imaginary component
      GM_A,    ///< \f$G_\mathrm{mA}\f$ Motor A conductance before contactors and relays
      BM_A,    ///< \f$B_\mathrm{mA}\f$ Motor A susceptance before contactors and relays
      IR_A,    ///< \f$I_{r,\mathrm{A}}\f$ Motor A current, real component
      II_A,    ///< \f$I_{i,\mathrm{A}}\f$ Motor A current, imaginary component
      GM_B,    ///< \f$G_\mathrm{mB}\f$ Motor B conductance before contactors and relays
      BM_B,    ///< \f$B_\mathrm{mB}\f$ Motor B susceptance before contactors and relays
      IR_B,    ///< \f$I_{r,\mathrm{B}}\f$ Motor B current, real component
      II_B,    ///< \f$I_{i,\mathrm{B}}\f$ Motor B current, imaginary component
      GM_C,    ///< \f$G_\mathrm{mC}\f$ Motor C conductance before contactors and relays
      BM_C,    ///< \f$B_\mathrm{mC}\f$ Motor C susceptance before contactors and relays
      IR_C,    ///< \f$I_{r,\mathrm{C}}\f$ Motor C current, real component
      II_C,    ///< \f$I_{i,\mathrm{C}}\f$ Motor C current, imaginary component
      GM_D,    ///< \f$G_\mathrm{mD}\f$ Motor D conductance before contactors and relays
      BM_D,    ///< \f$B_\mathrm{mD}\f$ Motor D susceptance before contactors and relays
      IR_D,    ///< \f$I_{r,\mathrm{D}}\f$ Motor D current, real component
      II_D,    ///< \f$I_{i,\mathrm{D}}\f$ Motor D current, imaginary component
      IR,      ///< \f$I_r\f$ Terminal current, real component (system base)
      II,      ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Cmpldw`.
    enum class CmpldwExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class CmpldwCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Composite load model of four motors, electronic load, and static load behind a transformer and feeder.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cmpldw : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename CmpldwData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Cmpldw, CmpldwData>;

      static constexpr auto OMEGA_A = static_cast<size_t>(CmpldwInternalVariables::OMEGA_A);
      static constexpr auto EPR_A   = static_cast<size_t>(CmpldwInternalVariables::EPR_A);
      static constexpr auto EPI_A   = static_cast<size_t>(CmpldwInternalVariables::EPI_A);
      static constexpr auto EPPR_A  = static_cast<size_t>(CmpldwInternalVariables::EPPR_A);
      static constexpr auto EPPI_A  = static_cast<size_t>(CmpldwInternalVariables::EPPI_A);
      static constexpr auto VF_A    = static_cast<size_t>(CmpldwInternalVariables::VF_A);
      static constexpr auto TEMP_A  = static_cast<size_t>(CmpldwInternalVariables::TEMP_A);
      static constexpr auto OMEGA_B = static_cast<size_t>(CmpldwInternalVariables::OMEGA_B);
      static constexpr auto EPR_B   = static_cast<size_t>(CmpldwInternalVariables::EPR_B);
      static constexpr auto EPI_B   = static_cast<size_t>(CmpldwInternalVariables::EPI_B);
      static constexpr auto EPPR_B  = static_cast<size_t>(CmpldwInternalVariables::EPPR_B);
      static constexpr auto EPPI_B  = static_cast<size_t>(CmpldwInternalVariables::EPPI_B);
      static constexpr auto VF_B    = static_cast<size_t>(CmpldwInternalVariables::VF_B);
      static constexpr auto TEMP_B  = static_cast<size_t>(CmpldwInternalVariables::TEMP_B);
      static constexpr auto OMEGA_C = static_cast<size_t>(CmpldwInternalVariables::OMEGA_C);
      static constexpr auto EPR_C   = static_cast<size_t>(CmpldwInternalVariables::EPR_C);
      static constexpr auto EPI_C   = static_cast<size_t>(CmpldwInternalVariables::EPI_C);
      static constexpr auto EPPR_C  = static_cast<size_t>(CmpldwInternalVariables::EPPR_C);
      static constexpr auto EPPI_C  = static_cast<size_t>(CmpldwInternalVariables::EPPI_C);
      static constexpr auto VF_C    = static_cast<size_t>(CmpldwInternalVariables::VF_C);
      static constexpr auto TEMP_C  = static_cast<size_t>(CmpldwInternalVariables::TEMP_C);
      static constexpr auto OMEGA_D = static_cast<size_t>(CmpldwInternalVariables::OMEGA_D);
      static constexpr auto EPR_D   = static_cast<size_t>(CmpldwInternalVariables::EPR_D);
      static constexpr auto EPI_D   = static_cast<size_t>(CmpldwInternalVariables::EPI_D);
      static constexpr auto EPPR_D  = static_cast<size_t>(CmpldwInternalVariables::EPPR_D);
      static constexpr auto EPPI_D  = static_cast<size_t>(CmpldwInternalVariables::EPPI_D);
      static constexpr auto VF_D    = static_cast<size_t>(CmpldwInternalVariables::VF_D);
      static constexpr auto TEMP_D  = static_cast<size_t>(CmpldwInternalVariables::TEMP_D);
      static constexpr auto FF      = static_cast<size_t>(CmpldwInternalVariables::FF);
      static constexpr auto GEL     = static_cast<size_t>(CmpldwInternalVariables::GEL);
      static constexpr auto GS      = static_cast<size_t>(CmpldwInternalVariables::GS);
      static constexpr auto BS      = static_cast<size_t>(CmpldwInternalVariables::BS);
      static constexpr auto VSR     = static_cast<size_t>(CmpldwInternalVariables::VSR);
      static constexpr auto VSI     = static_cast<size_t>(CmpldwInternalVariables::VSI);
      static constexpr auto VLR     = static_cast<size_t>(CmpldwInternalVariables::VLR);
      static constexpr auto VLI     = static_cast<size_t>(CmpldwInternalVariables::VLI);
      static constexpr auto IFR     = static_cast<size_t>(CmpldwInternalVariables::IFR);
      static constexpr auto IFI     = static_cast<size_t>(CmpldwInternalVariables::IFI);
      static constexpr auto GM_A    = static_cast<size_t>(CmpldwInternalVariables::GM_A);
      static constexpr auto BM_A    = static_cast<size_t>(CmpldwInternalVariables::BM_A);
      static constexpr auto IR_A    = static_cast<size_t>(CmpldwInternalVariables::IR_A);
      static constexpr auto II_A    = static_cast<size_t>(CmpldwInternalVariables::II_A);
      static constexpr auto GM_B    = static_cast<size_t>(CmpldwInternalVariables::GM_B);
      static constexpr auto BM_B    = static_cast<size_t>(CmpldwInternalVariables::BM_B);
      static constexpr auto IR_B    = static_cast<size_t>(CmpldwInternalVariables::IR_B);
      static constexpr auto II_B    = static_cast<size_t>(CmpldwInternalVariables::II_B);
      static constexpr auto GM_C    = static_cast<size_t>(CmpldwInternalVariables::GM_C);
      static constexpr auto BM_C    = static_cast<size_t>(CmpldwInternalVariables::BM_C);
      static constexpr auto IR_C    = static_cast<size_t>(CmpldwInternalVariables::IR_C);
      static constexpr auto II_C    = static_cast<size_t>(CmpldwInternalVariables::II_C);
      static constexpr auto GM_D    = static_cast<size_t>(CmpldwInternalVariables::GM_D);
      static constexpr auto BM_D    = static_cast<size_t>(CmpldwInternalVariables::BM_D);
      static constexpr auto IR_D    = static_cast<size_t>(CmpldwInternalVariables::IR_D);
      static constexpr auto II_D    = static_cast<size_t>(CmpldwInternalVariables::II_D);
      static constexpr auto Y_IR    = static_cast<size_t>(CmpldwInternalVariables::IR);
      static constexpr auto Y_II    = static_cast<size_t>(CmpldwInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(CmpldwExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(CmpldwExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(CmpldwExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(CmpldwCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(CmpldwCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = CMPLDW_MANIFEST;

      explicit Cmpldw(const ModelDataT& data);
      ~Cmpldw() override;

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

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT speed_a_{ZERO<RealT>};
      RealT speed_b_{ZERO<RealT>};
      RealT speed_c_{ZERO<RealT>};
      RealT speed_d_{ZERO<RealT>};
      RealT bf_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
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

      /// Derived from the parameters and the initial operating point
      RealT M3A_{ZERO<RealT>};
      RealT M1A_{ZERO<RealT>};
      RealT XsA_{ZERO<RealT>};
      RealT TkA_{ZERO<RealT>};
      RealT dXsA_{ZERO<RealT>};
      RealT dXpA_{ZERO<RealT>};
      RealT GzA_{ZERO<RealT>};
      RealT BzA_{ZERO<RealT>};
      RealT HmA_{ZERO<RealT>};
      RealT GstA_{ZERO<RealT>};
      RealT BstA_{ZERO<RealT>};
      RealT RstA_{ZERO<RealT>};
      RealT KqA_{ZERO<RealT>};
      RealT Vc1A_{ZERO<RealT>};
      RealT Vc2A_{ZERO<RealT>};
      RealT Th1A_{ZERO<RealT>};
      RealT Th2A_{ZERO<RealT>};
      RealT TthA_{ZERO<RealT>};
      RealT M3B_{ZERO<RealT>};
      RealT M1B_{ZERO<RealT>};
      RealT XsB_{ZERO<RealT>};
      RealT TkB_{ZERO<RealT>};
      RealT dXsB_{ZERO<RealT>};
      RealT dXpB_{ZERO<RealT>};
      RealT GzB_{ZERO<RealT>};
      RealT BzB_{ZERO<RealT>};
      RealT HmB_{ZERO<RealT>};
      RealT GstB_{ZERO<RealT>};
      RealT BstB_{ZERO<RealT>};
      RealT RstB_{ZERO<RealT>};
      RealT KqB_{ZERO<RealT>};
      RealT Vc1B_{ZERO<RealT>};
      RealT Vc2B_{ZERO<RealT>};
      RealT Th1B_{ZERO<RealT>};
      RealT Th2B_{ZERO<RealT>};
      RealT TthB_{ZERO<RealT>};
      RealT M3C_{ZERO<RealT>};
      RealT M1C_{ZERO<RealT>};
      RealT XsC_{ZERO<RealT>};
      RealT TkC_{ZERO<RealT>};
      RealT dXsC_{ZERO<RealT>};
      RealT dXpC_{ZERO<RealT>};
      RealT GzC_{ZERO<RealT>};
      RealT BzC_{ZERO<RealT>};
      RealT HmC_{ZERO<RealT>};
      RealT GstC_{ZERO<RealT>};
      RealT BstC_{ZERO<RealT>};
      RealT RstC_{ZERO<RealT>};
      RealT KqC_{ZERO<RealT>};
      RealT Vc1C_{ZERO<RealT>};
      RealT Vc2C_{ZERO<RealT>};
      RealT Th1C_{ZERO<RealT>};
      RealT Th2C_{ZERO<RealT>};
      RealT TthC_{ZERO<RealT>};
      RealT M3D_{ZERO<RealT>};
      RealT M1D_{ZERO<RealT>};
      RealT XsD_{ZERO<RealT>};
      RealT TkD_{ZERO<RealT>};
      RealT dXsD_{ZERO<RealT>};
      RealT dXpD_{ZERO<RealT>};
      RealT GzD_{ZERO<RealT>};
      RealT BzD_{ZERO<RealT>};
      RealT HmD_{ZERO<RealT>};
      RealT GstD_{ZERO<RealT>};
      RealT BstD_{ZERO<RealT>};
      RealT RstD_{ZERO<RealT>};
      RealT KqD_{ZERO<RealT>};
      RealT Vc1D_{ZERO<RealT>};
      RealT Vc2D_{ZERO<RealT>};
      RealT Th1D_{ZERO<RealT>};
      RealT Th2D_{ZERO<RealT>};
      RealT TthD_{ZERO<RealT>};
      RealT Tf_{ZERO<RealT>};
      RealT Kp2_{ZERO<RealT>};
      RealT Np2_{ZERO<RealT>};
      RealT Kq1_{ZERO<RealT>};
      RealT Nq1_{ZERO<RealT>};
      RealT Kq2_{ZERO<RealT>};
      RealT Nq2_{ZERO<RealT>};
      RealT CmpKpf_{ZERO<RealT>};
      RealT CmpKqf_{ZERO<RealT>};
      RealT Vbk_{ZERO<RealT>};
      RealT Fst_{ZERO<RealT>};
      RealT P3_{ZERO<RealT>};
      RealT Q3_{ZERO<RealT>};
      RealT kel_{ZERO<RealT>};
      RealT kst_{ZERO<RealT>};
      RealT Tg_{ZERO<RealT>};
      RealT Vlo_{ZERO<RealT>};
      RealT Xt_{ZERO<RealT>};
      RealT WA_{ZERO<RealT>};
      RealT TloadA_{ZERO<RealT>};
      RealT PoA_{ZERO<RealT>};
      RealT QoA_{ZERO<RealT>};
      RealT WB_{ZERO<RealT>};
      RealT TloadB_{ZERO<RealT>};
      RealT PoB_{ZERO<RealT>};
      RealT QoB_{ZERO<RealT>};
      RealT WC_{ZERO<RealT>};
      RealT TloadC_{ZERO<RealT>};
      RealT PoC_{ZERO<RealT>};
      RealT QoC_{ZERO<RealT>};
      RealT WD_{ZERO<RealT>};
      RealT TloadD_{ZERO<RealT>};
      RealT PoD_{ZERO<RealT>};
      RealT QoD_{ZERO<RealT>};
      RealT Pel0_{ZERO<RealT>};
      RealT Pst_{ZERO<RealT>};
      RealT Qst_{ZERO<RealT>};
      RealT kt_{ZERO<RealT>};
      RealT Rf_{ZERO<RealT>};
      RealT Xf_{ZERO<RealT>};
      RealT Bf1_{ZERO<RealT>};
      RealT Bf2_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
