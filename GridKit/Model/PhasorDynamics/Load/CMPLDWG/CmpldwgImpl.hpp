/**
 * @file CmpldwgImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CMPLDWG load model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDWG/Cmpldwg.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDWG/CmpldwgData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a CMPLDWG load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cmpldwg<scalar_type, index_type>::Cmpldwg(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<CmpldwgInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<CmpldwgExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<CmpldwgCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Cmpldwg<scalar_type, index_type>::~Cmpldwg() = default;

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();
      return 0;
    }

    /**
     * @brief Validate the CMPLDWG configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cmpldwg<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cmpldwg");

      bus_ports_.verify(checks, this->parent_);

      checks.check(LTC_ == 0, "LTC must be 0, the tap set at initialization; a moving tap is not modeled");
      checks.check(step_ > ZERO<RealT> && Tmin_ < Tmax_, "step must be positive, and Tmin less than Tmax");
      checks.check(Tmin_ + Tfixls_ > ONE<RealT>, "Tmin + Tfixls must exceed 1");
      checks.check(ZERO<RealT> < Vmin_ && Vmin_ <= Vmax_, "Vmin must be positive and must not exceed Vmax");
      checks.check(Tfixhs_ > ZERO<RealT> && Tfixls_ > ZERO<RealT>, "Tfixhs and Tfixls must be positive");
      checks.check(Fb_ <= ONE<RealT>, "Fb must not exceed 1");
      checks.check(Fst_ >= ZERO<RealT>, "the sum of FmA, FmB, FmC, FmD, and Fel must not exceed 1");
      checks.check(ZERO<RealT> < Vd2_ && Vd2_ < Vd1_, "Vd2 must be positive and less than Vd1");
      checks.check(ZERO<RealT> < std::abs(PFel_) && std::abs(PFel_) <= ONE<RealT> && ZERO<RealT> < std::abs(PFs_) && std::abs(PFs_) <= ONE<RealT>, "PFel and PFs must be nonzero and between -1 and 1");
      checks.check(Fel_ == ZERO<RealT> || frcel_ == ONE<RealT>, "frcel must be 1; partial recovery is not modeled");
      checks.check(Mtypa_ == 1 || Mtypa_ == 3, "Mtypa must be 1 or 3");
      checks.check(LFma_ > ZERO<RealT>, "LFma must be positive");
      checks.check(Mtypa_ == 1 || (ZERO<RealT> < Lpa_Rstalla_ && Lpa_Rstalla_ < Lsa_Vstalla_), "Lpa_Rstalla must be positive and less than Lsa_Vstalla for type 3");
      checks.check(Mtypa_ == 1 || Tppoa_Frsta_ == ZERO<RealT> || (ZERO<RealT> < Lppa_Xstalla_ && Lppa_Xstalla_ <= Lpa_Rstalla_), "Lppa_Xstalla must be positive and must not exceed Lpa_Rstalla for type 3 with a double cage");
      checks.check(Mtypa_ == 1 || (Rsa_CompPFa_ >= ZERO<RealT> && Tpoa_Tstalla_ > ZERO<RealT> && Ha_Vrsta_ > ZERO<RealT>), "Rsa_CompPFa must be nonnegative, and Tpoa_Tstalla and Ha_Vrsta positive for type 3");
      checks.check(FmA_ == ZERO<RealT> || Mtypa_ == 1 || (Ftr1a_TTr1a_ == ZERO<RealT> && Ftr2a_Vc1ona_ == ZERO<RealT>), "Ftr1a_TTr1a and Ftr2a_Vc1ona must be 0 for type 3; tripping is not modeled");
      checks.check(Mtypa_ == 3 || (ZERO<RealT> < Rsa_CompPFa_ && Rsa_CompPFa_ <= ONE<RealT>), "Rsa_CompPFa must be positive and not above 1 for type 1");
      checks.check(Mtypa_ == 3 || (Lpa_Rstalla_ >= ZERO<RealT> && Lppa_Xstalla_ > ZERO<RealT>), "Lpa_Rstalla must be nonnegative and Lppa_Xstalla positive for type 1");
      checks.check(Mtypa_ == 3 || (ZERO<RealT> <= Ttr2a_Vc2offa_ && Ttr2a_Vc2offa_ < Vtr2a_Vc1offa_), "Ttr2a_Vc2offa must be nonnegative and less than Vtr2a_Vc1offa for type 1");
      checks.check(Mtypa_ == 3 || (Trc2a_Ttha_ > ZERO<RealT> && ZERO<RealT> < Th1ta_ && Th1ta_ < Th2ta_), "Trc2a_Ttha and Th1ta must be positive, and Th1ta less than Th2ta for type 1");
      checks.check(FmA_ == ZERO<RealT> || Mtypa_ == 3 || (Tpoa_Tstalla_ >= static_cast<RealT>(9999.0)), "Tpoa_Tstalla must be at least 9999 for type 1; stalling is not modeled");
      checks.check(FmA_ == ZERO<RealT> || Mtypa_ == 3 || (Vtr1a_Fuvra_ == ZERO<RealT>), "Vtr1a_Fuvra must be 0 for type 1; undervoltage relays are not modeled");
      checks.check(FmA_ == ZERO<RealT> || Mtypa_ == 3 || (Ftr2a_Vc1ona_ == Vtr2a_Vc1offa_ && Vrc2a_Vc2ona_ == Ttr2a_Vc2offa_), "Ftr2a_Vc1ona and Vrc2a_Vc2ona must equal Vtr2a_Vc1offa and Ttr2a_Vc2offa for type 1; contactor hysteresis is not modeled");
      checks.check(Mtypb_ == 1 || Mtypb_ == 3, "Mtypb must be 1 or 3");
      checks.check(LFmb_ > ZERO<RealT>, "LFmb must be positive");
      checks.check(Mtypb_ == 1 || (ZERO<RealT> < Lpb_Rstallb_ && Lpb_Rstallb_ < Lsb_Vstallb_), "Lpb_Rstallb must be positive and less than Lsb_Vstallb for type 3");
      checks.check(Mtypb_ == 1 || Tppob_Frstb_ == ZERO<RealT> || (ZERO<RealT> < Lppb_Xstallb_ && Lppb_Xstallb_ <= Lpb_Rstallb_), "Lppb_Xstallb must be positive and must not exceed Lpb_Rstallb for type 3 with a double cage");
      checks.check(Mtypb_ == 1 || (Rsb_CompPFb_ >= ZERO<RealT> && Tpob_Tstallb_ > ZERO<RealT> && Hb_Vrstb_ > ZERO<RealT>), "Rsb_CompPFb must be nonnegative, and Tpob_Tstallb and Hb_Vrstb positive for type 3");
      checks.check(FmB_ == ZERO<RealT> || Mtypb_ == 1 || (Ftr1b_TTr1b_ == ZERO<RealT> && Ftr2b_Vc1onb_ == ZERO<RealT>), "Ftr1b_TTr1b and Ftr2b_Vc1onb must be 0 for type 3; tripping is not modeled");
      checks.check(Mtypb_ == 3 || (ZERO<RealT> < Rsb_CompPFb_ && Rsb_CompPFb_ <= ONE<RealT>), "Rsb_CompPFb must be positive and not above 1 for type 1");
      checks.check(Mtypb_ == 3 || (Lpb_Rstallb_ >= ZERO<RealT> && Lppb_Xstallb_ > ZERO<RealT>), "Lpb_Rstallb must be nonnegative and Lppb_Xstallb positive for type 1");
      checks.check(Mtypb_ == 3 || (ZERO<RealT> <= Ttr2b_Vc2offb_ && Ttr2b_Vc2offb_ < Vtr2b_Vc1offb_), "Ttr2b_Vc2offb must be nonnegative and less than Vtr2b_Vc1offb for type 1");
      checks.check(Mtypb_ == 3 || (Trc2b_Tthb_ > ZERO<RealT> && ZERO<RealT> < Th1tb_ && Th1tb_ < Th2tb_), "Trc2b_Tthb and Th1tb must be positive, and Th1tb less than Th2tb for type 1");
      checks.check(FmB_ == ZERO<RealT> || Mtypb_ == 3 || (Tpob_Tstallb_ >= static_cast<RealT>(9999.0)), "Tpob_Tstallb must be at least 9999 for type 1; stalling is not modeled");
      checks.check(FmB_ == ZERO<RealT> || Mtypb_ == 3 || (Vtr1b_Fuvrb_ == ZERO<RealT>), "Vtr1b_Fuvrb must be 0 for type 1; undervoltage relays are not modeled");
      checks.check(FmB_ == ZERO<RealT> || Mtypb_ == 3 || (Ftr2b_Vc1onb_ == Vtr2b_Vc1offb_ && Vrc2b_Vc2onb_ == Ttr2b_Vc2offb_), "Ftr2b_Vc1onb and Vrc2b_Vc2onb must equal Vtr2b_Vc1offb and Ttr2b_Vc2offb for type 1; contactor hysteresis is not modeled");
      checks.check(Mtypc_ == 1 || Mtypc_ == 3, "Mtypc must be 1 or 3");
      checks.check(LFmc_ > ZERO<RealT>, "LFmc must be positive");
      checks.check(Mtypc_ == 1 || (ZERO<RealT> < Lpc_Rstallc_ && Lpc_Rstallc_ < Lsc_Vstallc_), "Lpc_Rstallc must be positive and less than Lsc_Vstallc for type 3");
      checks.check(Mtypc_ == 1 || Tppoc_Frstc_ == ZERO<RealT> || (ZERO<RealT> < Lppc_Xstallc_ && Lppc_Xstallc_ <= Lpc_Rstallc_), "Lppc_Xstallc must be positive and must not exceed Lpc_Rstallc for type 3 with a double cage");
      checks.check(Mtypc_ == 1 || (Rsc_CompPFc_ >= ZERO<RealT> && Tpoc_Tstallc_ > ZERO<RealT> && Hc_Vrstc_ > ZERO<RealT>), "Rsc_CompPFc must be nonnegative, and Tpoc_Tstallc and Hc_Vrstc positive for type 3");
      checks.check(FmC_ == ZERO<RealT> || Mtypc_ == 1 || (Ftr1c_TTr1c_ == ZERO<RealT> && Ftr2c_Vc1onc_ == ZERO<RealT>), "Ftr1c_TTr1c and Ftr2c_Vc1onc must be 0 for type 3; tripping is not modeled");
      checks.check(Mtypc_ == 3 || (ZERO<RealT> < Rsc_CompPFc_ && Rsc_CompPFc_ <= ONE<RealT>), "Rsc_CompPFc must be positive and not above 1 for type 1");
      checks.check(Mtypc_ == 3 || (Lpc_Rstallc_ >= ZERO<RealT> && Lppc_Xstallc_ > ZERO<RealT>), "Lpc_Rstallc must be nonnegative and Lppc_Xstallc positive for type 1");
      checks.check(Mtypc_ == 3 || (ZERO<RealT> <= Ttr2c_Vc2offc_ && Ttr2c_Vc2offc_ < Vtr2c_Vc1offc_), "Ttr2c_Vc2offc must be nonnegative and less than Vtr2c_Vc1offc for type 1");
      checks.check(Mtypc_ == 3 || (Trc2c_Tthc_ > ZERO<RealT> && ZERO<RealT> < Th1tc_ && Th1tc_ < Th2tc_), "Trc2c_Tthc and Th1tc must be positive, and Th1tc less than Th2tc for type 1");
      checks.check(FmC_ == ZERO<RealT> || Mtypc_ == 3 || (Tpoc_Tstallc_ >= static_cast<RealT>(9999.0)), "Tpoc_Tstallc must be at least 9999 for type 1; stalling is not modeled");
      checks.check(FmC_ == ZERO<RealT> || Mtypc_ == 3 || (Vtr1c_Fuvrc_ == ZERO<RealT>), "Vtr1c_Fuvrc must be 0 for type 1; undervoltage relays are not modeled");
      checks.check(FmC_ == ZERO<RealT> || Mtypc_ == 3 || (Ftr2c_Vc1onc_ == Vtr2c_Vc1offc_ && Vrc2c_Vc2onc_ == Ttr2c_Vc2offc_), "Ftr2c_Vc1onc and Vrc2c_Vc2onc must equal Vtr2c_Vc1offc and Ttr2c_Vc2offc for type 1; contactor hysteresis is not modeled");
      checks.check(Mtypd_ == 1 || Mtypd_ == 3, "Mtypd must be 1 or 3");
      checks.check(LFmd_ > ZERO<RealT>, "LFmd must be positive");
      checks.check(Mtypd_ == 1 || (ZERO<RealT> < Lpd_Rstalld_ && Lpd_Rstalld_ < Lsd_Vstalld_), "Lpd_Rstalld must be positive and less than Lsd_Vstalld for type 3");
      checks.check(Mtypd_ == 1 || Tppod_Frstd_ == ZERO<RealT> || (ZERO<RealT> < Lppd_Xstalld_ && Lppd_Xstalld_ <= Lpd_Rstalld_), "Lppd_Xstalld must be positive and must not exceed Lpd_Rstalld for type 3 with a double cage");
      checks.check(Mtypd_ == 1 || (Rsd_CompPFd_ >= ZERO<RealT> && Tpod_Tstalld_ > ZERO<RealT> && Hd_Vrstd_ > ZERO<RealT>), "Rsd_CompPFd must be nonnegative, and Tpod_Tstalld and Hd_Vrstd positive for type 3");
      checks.check(FmD_ == ZERO<RealT> || Mtypd_ == 1 || (Ftr1d_TTr1d_ == ZERO<RealT> && Ftr2d_Vc1ond_ == ZERO<RealT>), "Ftr1d_TTr1d and Ftr2d_Vc1ond must be 0 for type 3; tripping is not modeled");
      checks.check(Mtypd_ == 3 || (ZERO<RealT> < Rsd_CompPFd_ && Rsd_CompPFd_ <= ONE<RealT>), "Rsd_CompPFd must be positive and not above 1 for type 1");
      checks.check(Mtypd_ == 3 || (Lpd_Rstalld_ >= ZERO<RealT> && Lppd_Xstalld_ > ZERO<RealT>), "Lpd_Rstalld must be nonnegative and Lppd_Xstalld positive for type 1");
      checks.check(Mtypd_ == 3 || (ZERO<RealT> <= Ttr2d_Vc2offd_ && Ttr2d_Vc2offd_ < Vtr2d_Vc1offd_), "Ttr2d_Vc2offd must be nonnegative and less than Vtr2d_Vc1offd for type 1");
      checks.check(Mtypd_ == 3 || (Trc2d_Tthd_ > ZERO<RealT> && ZERO<RealT> < Th1td_ && Th1td_ < Th2td_), "Trc2d_Tthd and Th1td must be positive, and Th1td less than Th2td for type 1");
      checks.check(FmD_ == ZERO<RealT> || Mtypd_ == 3 || (Tpod_Tstalld_ >= static_cast<RealT>(9999.0)), "Tpod_Tstalld must be at least 9999 for type 1; stalling is not modeled");
      checks.check(FmD_ == ZERO<RealT> || Mtypd_ == 3 || (Vtr1d_Fuvrd_ == ZERO<RealT>), "Vtr1d_Fuvrd must be 0 for type 1; undervoltage relays are not modeled");
      checks.check(FmD_ == ZERO<RealT> || Mtypd_ == 3 || (Ftr2d_Vc1ond_ == Vtr2d_Vc1offd_ && Vrc2d_Vc2ond_ == Ttr2d_Vc2offd_), "Ftr2d_Vc1ond and Vrc2d_Vc2ond must equal Vtr2d_Vc1offd and Ttr2d_Vc2offd for type 1; contactor hysteresis is not modeled");
      checks.check(DGtype_ <= 1, "DGtype must be 0 or 1");
      checks.check(pflgdg_ <= 2, "pflgdg must be 0, 1, or 2");
      checks.check(Pgdg_ >= ZERO<RealT>, "Pgdg must be nonnegative");
      checks.check(pflgdg_ != 0 || Pgdg_ < ONE<RealT>, "Pgdg must be less than 1 if pflgdg is 0");
      checks.check(ZERO<RealT> < std::abs(Pfdg_) && std::abs(Pfdg_) <= ONE<RealT>, "Pfdg must be nonzero and between -1 and 1");
      checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
      checks.check(Vt0_ < Vt1_ && Vt1_ < Vt2_ && Vt2_ < Vt3_, "Vt0 to Vt3 must be increasing");
      checks.check(Vrec_ == ONE<RealT>, "Vrec must be 1; partial and permanent voltage cut-out are not modeled");
      checks.check(ft0_ < ft1_ && ft1_ < ft2_ && ft2_ < ft3_, "ft0 to ft3 must be increasing");
      checks.check(frec_ == ONE<RealT>, "frec must be 1; partial and permanent frequency cut-out are not modeled");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Cmpldwg: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto* y = y_.getData();
      auto* w = w_.getData();
      auto* h = h_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      w[FREQ] = ScalarT{freq_};
      w_.setDataUpdated();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       mbase{Mbase_ * static_cast<RealT>(1.0e6)};
      if (Mbase_ < ZERO<RealT>)
      {
        mbase = p * va_system_base_ / -Mbase_;
      }
      if (Mbase_ == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / static_cast<RealT>(0.8);
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Cmpldwg: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      W0_  = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;
      Wt0_ = TWO<RealT> * std::numbers::pi_v<RealT> * ft0_;
      Wt1_ = TWO<RealT> * std::numbers::pi_v<RealT> * ft1_;
      Wt2_ = TWO<RealT> * std::numbers::pi_v<RealT> * ft2_;
      Wt3_ = TWO<RealT> * std::numbers::pi_v<RealT> * ft3_;

      // Transformer ratio with the low-side bus in the middle of Vmin and Vmax, in steps of the tap
      const ScalarT vhr = vr - Xt_ * this->toComponentBase(ii);
      const ScalarT vhi = vi + Xt_ * this->toComponentBase(ir);
      ScalarT       tap = HALF<RealT> * (Vmin_ + Vmax_) * Tfixhs_ / std::sqrt(vhr * vhr + vhi * vhi) + ONE<RealT> - Tfixls_;
      tap               = std::clamp(static_cast<RealT>(Tmin_ + step_ * std::round(static_cast<RealT>((tap - Tmin_) / step_))), Tmin_, Tmax_);
      Kt_               = ONE<RealT>;
      if (Xxf_ > ZERO<RealT>)
      {
        Kt_ = static_cast<RealT>((tap + Tfixls_ - ONE<RealT>) / Tfixhs_);
      }
      Bsh_           = Bss_ + Fb_ * bf_;
      Bf2_           = (ONE<RealT> - Fb_) * bf_;
      Ktx_           = Kt_ * Xt_;
      const RealT ks = ONE<RealT> - Kt_ * Ktx_ * Bsh_;
      if (ks <= ZERO<RealT>)
      {
        Log::error() << "Cmpldwg: the shunt at the low-side bus exceeds the transformer susceptance\n";
        return 1;
      }
      Kts_ = Kt_ / ks;

      const ScalarT vsr = Kt_ * vhr;
      const ScalarT vsi = Kt_ * vhi;
      const ScalarT ifi = -this->toComponentBase(ii) / Kt_ - Bsh_ * vsr;
      const ScalarT ifr = -this->toComponentBase(ir) / Kt_ + Bsh_ * vsi;

      // Scale the feeder impedance: load bus not below 0.95 and not more than 0.1 above the low-side bus
      constexpr RealT lowest = static_cast<RealT>(0.95);
      constexpr RealT rise   = static_cast<RealT>(0.1);
      const ScalarT   vlow   = std::sqrt(vsr * vsr + vsi * vsi);
      const ScalarT   dvr    = Rfdr_ * ifr - Xfdr_ * ifi;
      const ScalarT   dvi    = Rfdr_ * ifi + Xfdr_ * ifr;
      const ScalarT   drop2  = dvr * dvr + dvi * dvi;
      const ScalarT   along  = vsr * dvr + vsi * dvi;
      const ScalarT   full   = std::sqrt((vsr - dvr) * (vsr - dvr) + (vsi - dvi) * (vsi - dvi));
      ScalarT         scale{ONE<RealT>};
      if (full < lowest && vlow > lowest)
      {
        const ScalarT gap = vlow * vlow - lowest * lowest;
        scale             = gap / (along + std::sqrt(along * along - drop2 * gap));
      }
      if (full > vlow + rise)
      {
        const ScalarT gap = vlow * vlow - (vlow + rise) * (vlow + rise);
        scale             = (along + std::sqrt(along * along - drop2 * gap)) / drop2;
      }
      Rf_ = static_cast<RealT>(scale * Rfdr_);
      Xf_ = static_cast<RealT>(scale * Xfdr_);
      if (full < lowest && vlow <= lowest)
      {
        Rf_ = static_cast<RealT>(static_cast<RealT>(1.0e-7) * mbase / va_system_base_);
        Xf_ = static_cast<RealT>(static_cast<RealT>(1.0e-5) * mbase / va_system_base_);
      }

      const ScalarT vlr = vsr - Rf_ * ifr + Xf_ * ifi;
      const ScalarT vli = vsi - Rf_ * ifi - Xf_ * ifr;
      const ScalarT vl  = magnitude(vlr, vli);
      const ScalarT ff  = freq - ONE<RealT>;

      // The generation and the net load make up the gross load
      const ScalarT net   = vlr * ifr + vli * ifi;
      const RealT   mode0 = static_cast<RealT>(DGtype_ == 1 && pflgdg_ == 0);
      const RealT   mode1 = static_cast<RealT>(DGtype_ == 1 && pflgdg_ == 1);
      const RealT   mode2 = static_cast<RealT>(DGtype_ == 1 && pflgdg_ == 2);
      Pdg_                = mode1 * this->toComponentBase(Pgdg_ * static_cast<RealT>(1.0e6) / va_system_base_) + mode2 * this->toComponentBase(pdg_);
      if (pflgdg_ == 0)
      {
        Pdg_ = static_cast<RealT>(mode0 * Pgdg_ / (ONE<RealT> - Pgdg_) * net);
      }
      Kdg_ = std::sqrt(ONE<RealT> - Pfdg_ * Pfdg_) / Pfdg_;
      if (pflgdg_ == 2)
      {
        Kdg_ = ZERO<RealT>;
        if (pdg_ > ZERO<RealT>)
        {
          Kdg_ = qdg_ / pdg_;
        }
      }
      const ScalarT fdg  = connectedFraction(vl, freq);
      const ScalarT load = net + generationConductance(vl, fdg) * vl * vl;

      const std::array<RealT, MOTORS> speed{speed_a_, speed_b_, speed_c_, speed_d_};
      for (size_t k = 0; k < MOTORS; ++k)
      {
        const ScalarT dn = KP2 * power(Math::ramp(VBRK - vl), NP2);
        Qo_[k]           = Kq_[k] * LF_[k] - KQ1 * std::pow(ONE<RealT> - VBRK, NQ1);
        Po_[k]           = static_cast<RealT>(LF_[k] / (ONE<RealT> + KPF * ff) - dn);
        W_[k]            = static_cast<RealT>(Fm_[k] * load / LF_[k]);

        // Impedance of the motor at its initial speed
        const RealT   na   = W0_ * Tpo_[k] * speed[k];
        const RealT   nb   = W0_ * Tk_[k] * speed[k];
        const RealT   ka   = dXs_[k] / (ONE<RealT> + na * na);
        const RealT   kb   = dXp_[k] / (ONE<RealT> + nb * nb);
        const RealT   rz   = Ra_[k] - na * ka - nb * kb;
        const RealT   xz   = Xs_[k] + ka + kb;
        const ScalarT imr  = M3_[k] * (vlr * rz + vli * xz) / (rz * rz + xz * xz);
        const ScalarT imi  = M3_[k] * (vli * rz - vlr * xz) / (rz * rz + xz * xz);
        const ScalarT epr  = -ka * (imi + na * imr);
        const ScalarT epi  = ka * (imr - na * imi);
        const ScalarT eppr = epr - kb * (imi + nb * imr);
        const ScalarT eppi = epi + kb * (imr - nb * imi);
        Tload_[k]          = static_cast<RealT>((eppr * imr + eppi * imi) / std::pow(ONE<RealT> + speed[k], Etrq_[k]));

        auto* x    = y + k * MOTOR_SIZE;
        x[OMEGA_A] = speed[k];
        x[EPR_A]   = epr;
        x[EPI_A]   = epi;
        x[EPPR_A]  = eppr;
        x[EPPI_A]  = eppi;
        x[VF_A]    = vl;
        x[TEMP_A]  = heating(vl, motorConductance(vl, ff, k), motorSusceptance(vl, ff, k), k);
      }

      Pel0_             = static_cast<RealT>(Fel_ * load);
      Pst_              = static_cast<RealT>(Fst_ * load / (activeShape(vl, freq) * vl * vl));
      Qst_              = Kst_ * Pst_;
      const ScalarT gel = Pel0_ * electronicShape(vl);
      const ScalarT gs  = Pst_ * activeShape(vl, freq);
      const ScalarT bs  = Qst_ * reactiveShape(vl, freq);

      y[FF]  = ff;
      y[GEL] = gel;
      y[GS]  = gs;
      y[BS]  = bs;
      y[FDG] = fdg;
      y[VLR] = vlr;
      y[VLI] = vli;
      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      h[IR] = ScalarT{ir_};
      h[II] = ScalarT{ii_};
      h_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * @brief Identify the differential variables
     */
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA_A] = in_service_;
      tag_[EPR_A]   = in_service_;
      tag_[EPI_A]   = in_service_;
      tag_[EPPR_A]  = in_service_;
      tag_[EPPI_A]  = in_service_;
      tag_[VF_A]    = in_service_;
      tag_[TEMP_A]  = in_service_;
      tag_[OMEGA_B] = in_service_;
      tag_[EPR_B]   = in_service_;
      tag_[EPI_B]   = in_service_;
      tag_[EPPR_B]  = in_service_;
      tag_[EPPI_B]  = in_service_;
      tag_[VF_B]    = in_service_;
      tag_[TEMP_B]  = in_service_;
      tag_[OMEGA_C] = in_service_;
      tag_[EPR_C]   = in_service_;
      tag_[EPI_C]   = in_service_;
      tag_[EPPR_C]  = in_service_;
      tag_[EPPI_C]  = in_service_;
      tag_[VF_C]    = in_service_;
      tag_[TEMP_C]  = in_service_;
      tag_[OMEGA_D] = in_service_;
      tag_[EPR_D]   = in_service_;
      tag_[EPI_D]   = in_service_;
      tag_[EPPR_D]  = in_service_;
      tag_[EPPI_D]  = in_service_;
      tag_[VF_D]    = in_service_;
      tag_[TEMP_D]  = in_service_;
      tag_[FF]      = in_service_;
      tag_[GEL]     = in_service_;
      tag_[GS]      = in_service_;
      tag_[BS]      = in_service_;
      tag_[FDG]     = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[IR], &h_.getData()[IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cmpldwg<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cmpldwg<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[IR];
        bus->Ii() += h[II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Cmpldwg<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cmpldwg<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      const ScalarT omega_a = y[OMEGA_A];
      const ScalarT epr_a   = y[EPR_A];
      const ScalarT epi_a   = y[EPI_A];
      const ScalarT eppr_a  = y[EPPR_A];
      const ScalarT eppi_a  = y[EPPI_A];
      const ScalarT vf_a    = y[VF_A];
      const ScalarT temp_a  = y[TEMP_A];
      const ScalarT omega_b = y[OMEGA_B];
      const ScalarT epr_b   = y[EPR_B];
      const ScalarT epi_b   = y[EPI_B];
      const ScalarT eppr_b  = y[EPPR_B];
      const ScalarT eppi_b  = y[EPPI_B];
      const ScalarT vf_b    = y[VF_B];
      const ScalarT temp_b  = y[TEMP_B];
      const ScalarT omega_c = y[OMEGA_C];
      const ScalarT epr_c   = y[EPR_C];
      const ScalarT epi_c   = y[EPI_C];
      const ScalarT eppr_c  = y[EPPR_C];
      const ScalarT eppi_c  = y[EPPI_C];
      const ScalarT vf_c    = y[VF_C];
      const ScalarT temp_c  = y[TEMP_C];
      const ScalarT omega_d = y[OMEGA_D];
      const ScalarT epr_d   = y[EPR_D];
      const ScalarT epi_d   = y[EPI_D];
      const ScalarT eppr_d  = y[EPPR_D];
      const ScalarT eppi_d  = y[EPPI_D];
      const ScalarT vf_d    = y[VF_D];
      const ScalarT temp_d  = y[TEMP_D];
      const ScalarT ff      = y[FF];
      const ScalarT gel     = y[GEL];
      const ScalarT gs      = y[GS];
      const ScalarT bs      = y[BS];
      const ScalarT fdg     = y[FDG];
      const ScalarT vlr     = y[VLR];
      const ScalarT vli     = y[VLI];

      const ScalarT omega_a_dot = yp[OMEGA_A];
      const ScalarT epr_a_dot   = yp[EPR_A];
      const ScalarT epi_a_dot   = yp[EPI_A];
      const ScalarT eppr_a_dot  = yp[EPPR_A];
      const ScalarT eppi_a_dot  = yp[EPPI_A];
      const ScalarT vf_a_dot    = yp[VF_A];
      const ScalarT temp_a_dot  = yp[TEMP_A];
      const ScalarT omega_b_dot = yp[OMEGA_B];
      const ScalarT epr_b_dot   = yp[EPR_B];
      const ScalarT epi_b_dot   = yp[EPI_B];
      const ScalarT eppr_b_dot  = yp[EPPR_B];
      const ScalarT eppi_b_dot  = yp[EPPI_B];
      const ScalarT vf_b_dot    = yp[VF_B];
      const ScalarT temp_b_dot  = yp[TEMP_B];
      const ScalarT omega_c_dot = yp[OMEGA_C];
      const ScalarT epr_c_dot   = yp[EPR_C];
      const ScalarT epi_c_dot   = yp[EPI_C];
      const ScalarT eppr_c_dot  = yp[EPPR_C];
      const ScalarT eppi_c_dot  = yp[EPPI_C];
      const ScalarT vf_c_dot    = yp[VF_C];
      const ScalarT temp_c_dot  = yp[TEMP_C];
      const ScalarT omega_d_dot = yp[OMEGA_D];
      const ScalarT epr_d_dot   = yp[EPR_D];
      const ScalarT epi_d_dot   = yp[EPI_D];
      const ScalarT eppr_d_dot  = yp[EPPR_D];
      const ScalarT eppi_d_dot  = yp[EPPI_D];
      const ScalarT vf_d_dot    = yp[VF_D];
      const ScalarT temp_d_dot  = yp[TEMP_D];
      const ScalarT ff_dot      = yp[FF];
      const ScalarT gel_dot     = yp[GEL];
      const ScalarT gs_dot      = yp[GS];
      const ScalarT bs_dot      = yp[BS];
      const ScalarT fdg_dot     = yp[FDG];

      const ScalarT freq = w[FREQ];
      const ScalarT vr   = w[VR];
      const ScalarT vi   = w[VI];

      const ScalarT vl = magnitude(vlr, vli);

      const ScalarT gm_a = motorConductance(vf_a, ff, 0);
      const ScalarT bm_a = motorSusceptance(vf_a, ff, 0);
      const ScalarT on_a = connected(vf_a, temp_a, 0);
      const ScalarT ir_a = motorReal(y, on_a * gm_a, on_a * bm_a, 0);
      const ScalarT ii_a = motorImag(y, on_a * gm_a, on_a * bm_a, 0);
      const ScalarT fr_a = -(epr_a + dXs_[0] * ii_a) / Tpo_[0];
      const ScalarT fi_a = -(epi_a - dXs_[0] * ir_a) / Tpo_[0];
      const ScalarT te_a = eppr_a * ir_a + eppi_a * ii_a;
      const ScalarT gm_b = motorConductance(vf_b, ff, 1);
      const ScalarT bm_b = motorSusceptance(vf_b, ff, 1);
      const ScalarT on_b = connected(vf_b, temp_b, 1);
      const ScalarT ir_b = motorReal(y, on_b * gm_b, on_b * bm_b, 1);
      const ScalarT ii_b = motorImag(y, on_b * gm_b, on_b * bm_b, 1);
      const ScalarT fr_b = -(epr_b + dXs_[1] * ii_b) / Tpo_[1];
      const ScalarT fi_b = -(epi_b - dXs_[1] * ir_b) / Tpo_[1];
      const ScalarT te_b = eppr_b * ir_b + eppi_b * ii_b;
      const ScalarT gm_c = motorConductance(vf_c, ff, 2);
      const ScalarT bm_c = motorSusceptance(vf_c, ff, 2);
      const ScalarT on_c = connected(vf_c, temp_c, 2);
      const ScalarT ir_c = motorReal(y, on_c * gm_c, on_c * bm_c, 2);
      const ScalarT ii_c = motorImag(y, on_c * gm_c, on_c * bm_c, 2);
      const ScalarT fr_c = -(epr_c + dXs_[2] * ii_c) / Tpo_[2];
      const ScalarT fi_c = -(epi_c - dXs_[2] * ir_c) / Tpo_[2];
      const ScalarT te_c = eppr_c * ir_c + eppi_c * ii_c;
      const ScalarT gm_d = motorConductance(vf_d, ff, 3);
      const ScalarT bm_d = motorSusceptance(vf_d, ff, 3);
      const ScalarT on_d = connected(vf_d, temp_d, 3);
      const ScalarT ir_d = motorReal(y, on_d * gm_d, on_d * bm_d, 3);
      const ScalarT ii_d = motorImag(y, on_d * gm_d, on_d * bm_d, 3);
      const ScalarT fr_d = -(epr_d + dXs_[3] * ii_d) / Tpo_[3];
      const ScalarT fi_d = -(epi_d - dXs_[3] * ir_d) / Tpo_[3];
      const ScalarT te_d = eppr_d * ir_d + eppi_d * ii_d;

      const ScalarT gdg = generationConductance(vl, fdg);
      const ScalarT ifr = feederReal(y, gdg, W_[0] * ir_a + W_[1] * ir_b + W_[2] * ir_c + W_[3] * ir_d);
      const ScalarT ifi = feederImag(y, gdg, W_[0] * ii_a + W_[1] * ii_b + W_[2] * ii_c + W_[3] * ii_d);
      const ScalarT vsr = Kts_ * (vr + Ktx_ * ifi);
      const ScalarT vsi = Kts_ * (vi - Ktx_ * ifr);

      f[OMEGA_A] = -omega_a_dot + (te_a - torque(omega_a, 0)) / (TWO<RealT> * Hm_[0]);
      f[EPR_A]   = -epr_a_dot + fr_a - W0_ * omega_a * epi_a;
      f[EPI_A]   = -epi_a_dot + fi_a + W0_ * omega_a * epr_a;
      f[EPPR_A]  = -eppr_a_dot + fr_a + (epr_a - eppr_a - dXp_[0] * ii_a) / Tk_[0] - W0_ * omega_a * eppi_a;
      f[EPPI_A]  = -eppi_a_dot + fi_a + (epi_a - eppi_a + dXp_[0] * ir_a) / Tk_[0] + W0_ * omega_a * eppr_a;
      f[VF_A]    = -vf_a_dot + (vl - vf_a) / Tva_;
      f[TEMP_A]  = -temp_a_dot + (heating(vf_a, gm_a, bm_a, 0) - temp_a) / Tth_[0];
      f[OMEGA_B] = -omega_b_dot + (te_b - torque(omega_b, 1)) / (TWO<RealT> * Hm_[1]);
      f[EPR_B]   = -epr_b_dot + fr_b - W0_ * omega_b * epi_b;
      f[EPI_B]   = -epi_b_dot + fi_b + W0_ * omega_b * epr_b;
      f[EPPR_B]  = -eppr_b_dot + fr_b + (epr_b - eppr_b - dXp_[1] * ii_b) / Tk_[1] - W0_ * omega_b * eppi_b;
      f[EPPI_B]  = -eppi_b_dot + fi_b + (epi_b - eppi_b + dXp_[1] * ir_b) / Tk_[1] + W0_ * omega_b * eppr_b;
      f[VF_B]    = -vf_b_dot + (vl - vf_b) / Tvb_;
      f[TEMP_B]  = -temp_b_dot + (heating(vf_b, gm_b, bm_b, 1) - temp_b) / Tth_[1];
      f[OMEGA_C] = -omega_c_dot + (te_c - torque(omega_c, 2)) / (TWO<RealT> * Hm_[2]);
      f[EPR_C]   = -epr_c_dot + fr_c - W0_ * omega_c * epi_c;
      f[EPI_C]   = -epi_c_dot + fi_c + W0_ * omega_c * epr_c;
      f[EPPR_C]  = -eppr_c_dot + fr_c + (epr_c - eppr_c - dXp_[2] * ii_c) / Tk_[2] - W0_ * omega_c * eppi_c;
      f[EPPI_C]  = -eppi_c_dot + fi_c + (epi_c - eppi_c + dXp_[2] * ir_c) / Tk_[2] + W0_ * omega_c * eppr_c;
      f[VF_C]    = -vf_c_dot + (vl - vf_c) / Tvc_;
      f[TEMP_C]  = -temp_c_dot + (heating(vf_c, gm_c, bm_c, 2) - temp_c) / Tth_[2];
      f[OMEGA_D] = -omega_d_dot + (te_d - torque(omega_d, 3)) / (TWO<RealT> * Hm_[3]);
      f[EPR_D]   = -epr_d_dot + fr_d - W0_ * omega_d * epi_d;
      f[EPI_D]   = -epi_d_dot + fi_d + W0_ * omega_d * epr_d;
      f[EPPR_D]  = -eppr_d_dot + fr_d + (epr_d - eppr_d - dXp_[3] * ii_d) / Tk_[3] - W0_ * omega_d * eppi_d;
      f[EPPI_D]  = -eppi_d_dot + fi_d + (epi_d - eppi_d + dXp_[3] * ir_d) / Tk_[3] + W0_ * omega_d * eppr_d;
      f[VF_D]    = -vf_d_dot + (vl - vf_d) / Tvd_;
      f[TEMP_D]  = -temp_d_dot + (heating(vf_d, gm_d, bm_d, 3) - temp_d) / Tth_[3];
      f[FF]      = -ff_dot + (freq - ONE<RealT> - ff) / TF;
      f[GEL]     = -gel_dot + (Pel0_ * electronicShape(vl) - gel) / TG;
      f[GS]      = -gs_dot + (Pst_ * activeShape(vl, freq) - gs) / TG;
      f[BS]      = -bs_dot + (Qst_ * reactiveShape(vl, freq) - bs) / TG;
      f[FDG]     = -fdg_dot + (connectedFraction(vl, freq) - fdg) / TDG;
      f[VLR]     = -vlr + vsr - Rf_ * ifr + Xf_ * ifi;
      f[VLI]     = -vli + vsi - Rf_ * ifi - Xf_ * ifr;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cmpldwg<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT ff  = y[FF];
      const ScalarT fdg = y[FDG];
      const ScalarT vl  = magnitude(y[VLR], y[VLI]);

      const ScalarT vf_a = y[VF_A];
      const ScalarT on_a = connected(vf_a, y[TEMP_A], 0);
      const ScalarT ga_a = on_a * motorConductance(vf_a, ff, 0);
      const ScalarT ba_a = on_a * motorSusceptance(vf_a, ff, 0);
      const ScalarT ir_a = motorReal(y, ga_a, ba_a, 0);
      const ScalarT ii_a = motorImag(y, ga_a, ba_a, 0);

      const ScalarT vf_b = y[VF_B];
      const ScalarT on_b = connected(vf_b, y[TEMP_B], 1);
      const ScalarT ga_b = on_b * motorConductance(vf_b, ff, 1);
      const ScalarT ba_b = on_b * motorSusceptance(vf_b, ff, 1);
      const ScalarT ir_b = motorReal(y, ga_b, ba_b, 1);
      const ScalarT ii_b = motorImag(y, ga_b, ba_b, 1);

      const ScalarT vf_c = y[VF_C];
      const ScalarT on_c = connected(vf_c, y[TEMP_C], 2);
      const ScalarT ga_c = on_c * motorConductance(vf_c, ff, 2);
      const ScalarT ba_c = on_c * motorSusceptance(vf_c, ff, 2);
      const ScalarT ir_c = motorReal(y, ga_c, ba_c, 2);
      const ScalarT ii_c = motorImag(y, ga_c, ba_c, 2);

      const ScalarT vf_d = y[VF_D];
      const ScalarT on_d = connected(vf_d, y[TEMP_D], 3);
      const ScalarT ga_d = on_d * motorConductance(vf_d, ff, 3);
      const ScalarT ba_d = on_d * motorSusceptance(vf_d, ff, 3);
      const ScalarT ir_d = motorReal(y, ga_d, ba_d, 3);
      const ScalarT ii_d = motorImag(y, ga_d, ba_d, 3);

      const ScalarT gdg = generationConductance(vl, fdg);
      const ScalarT ifr = feederReal(y, gdg, W_[0] * ir_a + W_[1] * ir_b + W_[2] * ir_c + W_[3] * ir_d);
      const ScalarT ifi = feederImag(y, gdg, W_[0] * ii_a + W_[1] * ii_b + W_[2] * ii_c + W_[3] * ii_d);
      const ScalarT vsr = Kts_ * (vr + Ktx_ * ifi);
      const ScalarT vsi = Kts_ * (vi - Ktx_ * ifr);

      h[IR] = this->toSystemBase(Kt_ * (Bsh_ * vsi - ifr));
      h[II] = this->toSystemBase(-Kt_ * (Bsh_ * vsr + ifi));

      return 0;
    }

    //
    //  Private methods
    //

    /// Voltage magnitude
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::magnitude(ScalarT vr, ScalarT vi) const
    {
      return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
    }

    /// Power of a non-negative number
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::power(ScalarT x, RealT exponent) const
    {
      return std::exp(exponent * std::log(x + std::numeric_limits<RealT>::epsilon()));
    }

    /// Active power of the single-phase motor `k` that has not stalled
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::runningPower(ScalarT vf, ScalarT ff, size_t k) const
    {
      return (Po_[k] + KP2 * power(Math::ramp(VBRK - vf), NP2)) * (ONE<RealT> + KPF * ff);
    }

    /// Reactive power of the single-phase motor `k` that has not stalled
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::runningReactive(ScalarT vf, ScalarT ff, size_t k) const
    {
      const ScalarT up = KQ1 * power(Math::ramp(vf - VBRK), NQ1);
      const ScalarT dn = KQ2 * power(Math::ramp(VBRK - vf), NQ2);
      return (Qo_[k] + up + dn) * (ONE<RealT> + KQF * ff);
    }

    /// Conductance of motor `k` before contactors and relays
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::motorConductance(ScalarT vf, ScalarT ff, size_t k) const
    {
      const ScalarT vf2     = vf * vf + std::numeric_limits<RealT>::epsilon();
      const ScalarT p       = runningPower(vf, ff, k);
      const ScalarT stalled = Math::above(p, Gst_[k] * vf * vf);
      return M1_[k] * ((ONE<RealT> - stalled) * (p / vf2) + stalled * Gst_[k]);
    }

    /// Susceptance of motor `k` before contactors and relays
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::motorSusceptance(ScalarT vf, ScalarT ff, size_t k) const
    {
      const ScalarT vf2     = vf * vf + std::numeric_limits<RealT>::epsilon();
      const ScalarT q       = runningReactive(vf, ff, k);
      const ScalarT stalled = Math::above(runningPower(vf, ff, k), Gst_[k] * vf * vf);
      return M1_[k] * ((ONE<RealT> - stalled) * (q / vf2) + stalled * Bst_[k]);
    }

    /// Fraction of motor `k` that contactors and thermal relays leave connected
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::connected(ScalarT vf, ScalarT temp, size_t k) const
    {
      return Math::linseg(vf, Vc2_[k], Vc1_[k], ONE<RealT>) * (ONE<RealT> - Math::linseg(temp, Th1_[k], Th2_[k], ONE<RealT>));
    }

    /// Temperature that motor `k` approaches
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::heating(ScalarT vf, ScalarT gm, ScalarT bm, size_t k) const
    {
      const ScalarT v = Math::linseg(vf, Vc2_[k], Vc1_[k], ONE<RealT>) * vf;
      return Rst_[k] * (v * v) * (gm * gm + bm * bm);
    }

    /// Current of motor `k`, real component
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::motorReal(const ScalarT* y, ScalarT g, ScalarT b, size_t k) const
    {
      const auto* x = y + k * MOTOR_SIZE;
      return Gz_[k] * (y[VLR] - x[EPPR_A]) + Bz_[k] * (y[VLI] - x[EPPI_A]) + g * y[VLR] + b * y[VLI];
    }

    /// Current of motor `k`, imaginary component
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::motorImag(const ScalarT* y, ScalarT g, ScalarT b, size_t k) const
    {
      const auto* x = y + k * MOTOR_SIZE;
      return Gz_[k] * (y[VLI] - x[EPPI_A]) - Bz_[k] * (y[VLR] - x[EPPR_A]) + g * y[VLI] - b * y[VLR];
    }

    /// Load torque of motor `k`
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::torque(ScalarT omega, size_t k) const
    {
      const ScalarT wr = ONE<RealT> + omega;
      return Tload_[k] * power(wr * wr, HALF<RealT> * Etrq_[k]);
    }

    /// Conductance of the electronic load per unit of its initial power
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::electronicShape(ScalarT vl) const
    {
      const ScalarT vx = Math::max(vl, VLO);
      return Math::linseg(vl, Vd2_, Vd1_, ONE<RealT>) / (vx * vx);
    }

    /// Conductance of the static load per unit of its nominal power
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::activeShape(ScalarT vl, ScalarT freq) const
    {
      const ScalarT vx  = Math::max(vl, VLO);
      const ScalarT zip = P1c_ * power(vx, P1e_) + P2c_ * power(vx, P2e_) + P3_;
      const ScalarT df  = freq - ONE<RealT>;
      return zip / (vx * vx) * (ONE<RealT> + Pfrq_ * df);
    }

    /// Susceptance of the static load per unit of its nominal power
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::reactiveShape(ScalarT vl, ScalarT freq) const
    {
      const ScalarT vx  = Math::max(vl, VLO);
      const ScalarT zip = Q1c_ * power(vx, Q1e_) + Q2c_ * power(vx, Q2e_) + Q3_;
      const ScalarT df  = freq - ONE<RealT>;
      return zip / (vx * vx) * (ONE<RealT> + Qfrq_ * df);
    }

    /// Fraction of the generation inside the voltage and frequency limits
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::connectedFraction(ScalarT vl, ScalarT freq) const
    {
      const ScalarT wf = W0_ * freq;
      const ScalarT fv = Math::linseg(vl, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(vl, Vt2_, Vt3_, ONE<RealT>));
      const ScalarT ff = Math::linseg(wf, Wt0_, Wt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(wf, Wt2_, Wt3_, ONE<RealT>));
      return fv * ff;
    }

    /// Conductance of the generation with its current limit
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::generationConductance(ScalarT vl, ScalarT fdg) const
    {
      const ScalarT vd  = Math::max(vl, VT_MIN);
      const ScalarT id2 = (ONE<RealT> + Kdg_ * Kdg_) / (vd * vd);
      const ScalarT ki  = Imax_ / std::sqrt(Imax_ * Imax_ + Math::ramp(id2 - Imax_ * Imax_));
      return fdg * (Pdg_ * ki / (vd * vd));
    }

    /// Feeder current with the admittance of the generation and the current of all motors, real component
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::feederReal(const ScalarT* y, ScalarT gdg, ScalarT motors) const
    {
      const ScalarT gl = y[GEL] + y[GS];
      const ScalarT bl = Kel_ * y[GEL] + y[BS] - Bf2_;
      return motors + gl * y[VLR] + bl * y[VLI] - gdg * (y[VLR] + Kdg_ * y[VLI]);
    }

    /// Feeder current with the admittance of the generation and the current of all motors, imaginary component
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Cmpldwg<scalar_type, index_type>::feederImag(const ScalarT* y, ScalarT gdg, ScalarT motors) const
    {
      const ScalarT gl = y[GEL] + y[GS];
      const ScalarT bl = Kel_ * y[GEL] + y[BS] - Bf2_;
      return motors + gl * y[VLI] - bl * y[VLR] - gdg * (y[VLI] - Kdg_ * y[VLR]);
    }

    /// Active power of the generation on the load base
    template <typename scalar_type, typename index_type>
    scalar_type Cmpldwg<scalar_type, index_type>::generationPower() const
    {
      const auto*   y  = y_.getData();
      const ScalarT vl = magnitude(y[VLR], y[VLI]);
      return generationConductance(vl, y[FDG]) * vl * vl;
    }

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Cmpldwg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cmpldwg");
      const Model::ParameterReader    reader(data, "Cmpldwg");

      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      if (in_service_)
      {
        ir_ = initial_values.requireReal(InitialValue::ir);
        ii_ = initial_values.requireReal(InitialValue::ii);
      }
      freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
      speed_a_ = initial_values.requireReal(InitialValue::speed_a);
      speed_b_ = initial_values.requireReal(InitialValue::speed_b);
      speed_c_ = initial_values.requireReal(InitialValue::speed_c);
      speed_d_ = initial_values.requireReal(InitialValue::speed_d);
      bf_      = initial_values.requireReal(InitialValue::bf);
      pdg_     = initial_values.readReal(InitialValue::pdg).value_or(pdg_);
      qdg_     = initial_values.readReal(InitialValue::qdg).value_or(qdg_);

      Mbase_         = reader.readReal(Params::Mbase).value_or(Mbase_);
      Bss_           = reader.readReal(Params::Bss).value_or(Bss_);
      Rfdr_          = reader.readNonNegative(Params::Rfdr).value_or(Rfdr_);
      Xfdr_          = reader.readNonNegative(Params::Xfdr).value_or(Xfdr_);
      Fb_            = reader.readNonNegative(Params::Fb).value_or(Fb_);
      Xxf_           = reader.readNonNegative(Params::Xxf).value_or(Xxf_);
      Tfixhs_        = reader.readReal(Params::Tfixhs).value_or(Tfixhs_);
      Tfixls_        = reader.readReal(Params::Tfixls).value_or(Tfixls_);
      LTC_           = reader.readInteger(Params::LTC).value_or(LTC_);
      Tmin_          = reader.readReal(Params::Tmin).value_or(Tmin_);
      Tmax_          = reader.readReal(Params::Tmax).value_or(Tmax_);
      step_          = reader.readReal(Params::step).value_or(step_);
      Vmin_          = reader.readReal(Params::Vmin).value_or(Vmin_);
      Vmax_          = reader.readReal(Params::Vmax).value_or(Vmax_);
      FmA_           = reader.readNonNegative(Params::FmA).value_or(FmA_);
      FmB_           = reader.readNonNegative(Params::FmB).value_or(FmB_);
      FmC_           = reader.readNonNegative(Params::FmC).value_or(FmC_);
      FmD_           = reader.readNonNegative(Params::FmD).value_or(FmD_);
      Fel_           = reader.readNonNegative(Params::Fel).value_or(Fel_);
      PFel_          = reader.readReal(Params::PFel).value_or(PFel_);
      Vd1_           = reader.readReal(Params::Vd1).value_or(Vd1_);
      Vd2_           = reader.readReal(Params::Vd2).value_or(Vd2_);
      frcel_         = reader.readReal(Params::frcel).value_or(frcel_);
      PFs_           = reader.readReal(Params::PFs).value_or(PFs_);
      P1e_           = reader.readNonNegative(Params::P1e).value_or(P1e_);
      P1c_           = reader.readReal(Params::P1c).value_or(P1c_);
      P2e_           = reader.readNonNegative(Params::P2e).value_or(P2e_);
      P2c_           = reader.readReal(Params::P2c).value_or(P2c_);
      Pfrq_          = reader.readReal(Params::Pfrq).value_or(Pfrq_);
      Q1e_           = reader.readNonNegative(Params::Q1e).value_or(Q1e_);
      Q1c_           = reader.readReal(Params::Q1c).value_or(Q1c_);
      Q2e_           = reader.readNonNegative(Params::Q2e).value_or(Q2e_);
      Q2c_           = reader.readReal(Params::Q2c).value_or(Q2c_);
      Qfrq_          = reader.readReal(Params::Qfrq).value_or(Qfrq_);
      Mtypa_         = reader.readInteger(Params::Mtypa).value_or(Mtypa_);
      Mtypb_         = reader.readInteger(Params::Mtypb).value_or(Mtypb_);
      Mtypc_         = reader.readInteger(Params::Mtypc).value_or(Mtypc_);
      Mtypd_         = reader.readInteger(Params::Mtypd).value_or(Mtypd_);
      LFma_          = reader.readReal(Params::LFma).value_or(LFma_);
      Rsa_CompPFa_   = reader.readReal(Params::Rsa_CompPFa).value_or(Rsa_CompPFa_);
      Lsa_Vstalla_   = reader.readReal(Params::Lsa_Vstalla).value_or(Lsa_Vstalla_);
      Lpa_Rstalla_   = reader.readReal(Params::Lpa_Rstalla).value_or(Lpa_Rstalla_);
      Lppa_Xstalla_  = reader.readReal(Params::Lppa_Xstalla).value_or(Lppa_Xstalla_);
      Tpoa_Tstalla_  = reader.readReal(Params::Tpoa_Tstalla).value_or(Tpoa_Tstalla_);
      Tppoa_Frsta_   = reader.readNonNegative(Params::Tppoa_Frsta).value_or(Tppoa_Frsta_);
      Ha_Vrsta_      = reader.readReal(Params::Ha_Vrsta).value_or(Ha_Vrsta_);
      Etrqa_Trsta_   = reader.readNonNegative(Params::Etrqa_Trsta).value_or(Etrqa_Trsta_);
      Vtr1a_Fuvra_   = reader.readReal(Params::Vtr1a_Fuvra).value_or(Vtr1a_Fuvra_);
      Ttr1a_Vtr1a_   = reader.readReal(Params::Ttr1a_Vtr1a).value_or(Ttr1a_Vtr1a_);
      Ftr1a_TTr1a_   = reader.readReal(Params::Ftr1a_TTr1a).value_or(Ftr1a_TTr1a_);
      Vrc1a_Vtr2a_   = reader.readReal(Params::Vrc1a_Vtr2a).value_or(Vrc1a_Vtr2a_);
      Trc1a_Ttr2a_   = reader.readReal(Params::Trc1a_Ttr2a).value_or(Trc1a_Ttr2a_);
      Vtr2a_Vc1offa_ = reader.readReal(Params::Vtr2a_Vc1offa).value_or(Vtr2a_Vc1offa_);
      Ttr2a_Vc2offa_ = reader.readReal(Params::Ttr2a_Vc2offa).value_or(Ttr2a_Vc2offa_);
      Ftr2a_Vc1ona_  = reader.readReal(Params::Ftr2a_Vc1ona).value_or(Ftr2a_Vc1ona_);
      Vrc2a_Vc2ona_  = reader.readReal(Params::Vrc2a_Vc2ona).value_or(Vrc2a_Vc2ona_);
      Trc2a_Ttha_    = reader.readReal(Params::Trc2a_Ttha).value_or(Trc2a_Ttha_);
      Th1ta_         = reader.readReal(Params::Th1ta).value_or(Th1ta_);
      Th2ta_         = reader.readReal(Params::Th2ta).value_or(Th2ta_);
      Tva_           = reader.readNonNegative(Params::Tva).value_or(Tva_);
      LFmb_          = reader.readReal(Params::LFmb).value_or(LFmb_);
      Rsb_CompPFb_   = reader.readReal(Params::Rsb_CompPFb).value_or(Rsb_CompPFb_);
      Lsb_Vstallb_   = reader.readReal(Params::Lsb_Vstallb).value_or(Lsb_Vstallb_);
      Lpb_Rstallb_   = reader.readReal(Params::Lpb_Rstallb).value_or(Lpb_Rstallb_);
      Lppb_Xstallb_  = reader.readReal(Params::Lppb_Xstallb).value_or(Lppb_Xstallb_);
      Tpob_Tstallb_  = reader.readReal(Params::Tpob_Tstallb).value_or(Tpob_Tstallb_);
      Tppob_Frstb_   = reader.readNonNegative(Params::Tppob_Frstb).value_or(Tppob_Frstb_);
      Hb_Vrstb_      = reader.readReal(Params::Hb_Vrstb).value_or(Hb_Vrstb_);
      Etrqb_Trstb_   = reader.readNonNegative(Params::Etrqb_Trstb).value_or(Etrqb_Trstb_);
      Vtr1b_Fuvrb_   = reader.readReal(Params::Vtr1b_Fuvrb).value_or(Vtr1b_Fuvrb_);
      Ttr1b_Vtr1b_   = reader.readReal(Params::Ttr1b_Vtr1b).value_or(Ttr1b_Vtr1b_);
      Ftr1b_TTr1b_   = reader.readReal(Params::Ftr1b_TTr1b).value_or(Ftr1b_TTr1b_);
      Vrc1b_Vtr2b_   = reader.readReal(Params::Vrc1b_Vtr2b).value_or(Vrc1b_Vtr2b_);
      Trc1b_Ttr2b_   = reader.readReal(Params::Trc1b_Ttr2b).value_or(Trc1b_Ttr2b_);
      Vtr2b_Vc1offb_ = reader.readReal(Params::Vtr2b_Vc1offb).value_or(Vtr2b_Vc1offb_);
      Ttr2b_Vc2offb_ = reader.readReal(Params::Ttr2b_Vc2offb).value_or(Ttr2b_Vc2offb_);
      Ftr2b_Vc1onb_  = reader.readReal(Params::Ftr2b_Vc1onb).value_or(Ftr2b_Vc1onb_);
      Vrc2b_Vc2onb_  = reader.readReal(Params::Vrc2b_Vc2onb).value_or(Vrc2b_Vc2onb_);
      Trc2b_Tthb_    = reader.readReal(Params::Trc2b_Tthb).value_or(Trc2b_Tthb_);
      Th1tb_         = reader.readReal(Params::Th1tb).value_or(Th1tb_);
      Th2tb_         = reader.readReal(Params::Th2tb).value_or(Th2tb_);
      Tvb_           = reader.readNonNegative(Params::Tvb).value_or(Tvb_);
      LFmc_          = reader.readReal(Params::LFmc).value_or(LFmc_);
      Rsc_CompPFc_   = reader.readReal(Params::Rsc_CompPFc).value_or(Rsc_CompPFc_);
      Lsc_Vstallc_   = reader.readReal(Params::Lsc_Vstallc).value_or(Lsc_Vstallc_);
      Lpc_Rstallc_   = reader.readReal(Params::Lpc_Rstallc).value_or(Lpc_Rstallc_);
      Lppc_Xstallc_  = reader.readReal(Params::Lppc_Xstallc).value_or(Lppc_Xstallc_);
      Tpoc_Tstallc_  = reader.readReal(Params::Tpoc_Tstallc).value_or(Tpoc_Tstallc_);
      Tppoc_Frstc_   = reader.readNonNegative(Params::Tppoc_Frstc).value_or(Tppoc_Frstc_);
      Hc_Vrstc_      = reader.readReal(Params::Hc_Vrstc).value_or(Hc_Vrstc_);
      Etrqc_Trstc_   = reader.readNonNegative(Params::Etrqc_Trstc).value_or(Etrqc_Trstc_);
      Vtr1c_Fuvrc_   = reader.readReal(Params::Vtr1c_Fuvrc).value_or(Vtr1c_Fuvrc_);
      Ttr1c_Vtr1c_   = reader.readReal(Params::Ttr1c_Vtr1c).value_or(Ttr1c_Vtr1c_);
      Ftr1c_TTr1c_   = reader.readReal(Params::Ftr1c_TTr1c).value_or(Ftr1c_TTr1c_);
      Vrc1c_Vtr2c_   = reader.readReal(Params::Vrc1c_Vtr2c).value_or(Vrc1c_Vtr2c_);
      Trc1c_Ttr2c_   = reader.readReal(Params::Trc1c_Ttr2c).value_or(Trc1c_Ttr2c_);
      Vtr2c_Vc1offc_ = reader.readReal(Params::Vtr2c_Vc1offc).value_or(Vtr2c_Vc1offc_);
      Ttr2c_Vc2offc_ = reader.readReal(Params::Ttr2c_Vc2offc).value_or(Ttr2c_Vc2offc_);
      Ftr2c_Vc1onc_  = reader.readReal(Params::Ftr2c_Vc1onc).value_or(Ftr2c_Vc1onc_);
      Vrc2c_Vc2onc_  = reader.readReal(Params::Vrc2c_Vc2onc).value_or(Vrc2c_Vc2onc_);
      Trc2c_Tthc_    = reader.readReal(Params::Trc2c_Tthc).value_or(Trc2c_Tthc_);
      Th1tc_         = reader.readReal(Params::Th1tc).value_or(Th1tc_);
      Th2tc_         = reader.readReal(Params::Th2tc).value_or(Th2tc_);
      Tvc_           = reader.readNonNegative(Params::Tvc).value_or(Tvc_);
      LFmd_          = reader.readReal(Params::LFmd).value_or(LFmd_);
      Rsd_CompPFd_   = reader.readReal(Params::Rsd_CompPFd).value_or(Rsd_CompPFd_);
      Lsd_Vstalld_   = reader.readReal(Params::Lsd_Vstalld).value_or(Lsd_Vstalld_);
      Lpd_Rstalld_   = reader.readReal(Params::Lpd_Rstalld).value_or(Lpd_Rstalld_);
      Lppd_Xstalld_  = reader.readReal(Params::Lppd_Xstalld).value_or(Lppd_Xstalld_);
      Tpod_Tstalld_  = reader.readReal(Params::Tpod_Tstalld).value_or(Tpod_Tstalld_);
      Tppod_Frstd_   = reader.readNonNegative(Params::Tppod_Frstd).value_or(Tppod_Frstd_);
      Hd_Vrstd_      = reader.readReal(Params::Hd_Vrstd).value_or(Hd_Vrstd_);
      Etrqd_Trstd_   = reader.readNonNegative(Params::Etrqd_Trstd).value_or(Etrqd_Trstd_);
      Vtr1d_Fuvrd_   = reader.readReal(Params::Vtr1d_Fuvrd).value_or(Vtr1d_Fuvrd_);
      Ttr1d_Vtr1d_   = reader.readReal(Params::Ttr1d_Vtr1d).value_or(Ttr1d_Vtr1d_);
      Ftr1d_TTr1d_   = reader.readReal(Params::Ftr1d_TTr1d).value_or(Ftr1d_TTr1d_);
      Vrc1d_Vtr2d_   = reader.readReal(Params::Vrc1d_Vtr2d).value_or(Vrc1d_Vtr2d_);
      Trc1d_Ttr2d_   = reader.readReal(Params::Trc1d_Ttr2d).value_or(Trc1d_Ttr2d_);
      Vtr2d_Vc1offd_ = reader.readReal(Params::Vtr2d_Vc1offd).value_or(Vtr2d_Vc1offd_);
      Ttr2d_Vc2offd_ = reader.readReal(Params::Ttr2d_Vc2offd).value_or(Ttr2d_Vc2offd_);
      Ftr2d_Vc1ond_  = reader.readReal(Params::Ftr2d_Vc1ond).value_or(Ftr2d_Vc1ond_);
      Vrc2d_Vc2ond_  = reader.readReal(Params::Vrc2d_Vc2ond).value_or(Vrc2d_Vc2ond_);
      Trc2d_Tthd_    = reader.readReal(Params::Trc2d_Tthd).value_or(Trc2d_Tthd_);
      Th1td_         = reader.readReal(Params::Th1td).value_or(Th1td_);
      Th2td_         = reader.readReal(Params::Th2td).value_or(Th2td_);
      Tvd_           = reader.readNonNegative(Params::Tvd).value_or(Tvd_);
      DGtype_        = reader.readInteger(Params::DGtype).value_or(DGtype_);
      pflgdg_        = reader.readInteger(Params::pflgdg).value_or(pflgdg_);
      Pgdg_          = reader.readReal(Params::Pgdg).value_or(Pgdg_);
      Pfdg_          = reader.readReal(Params::Pfdg).value_or(Pfdg_);
      Imax_          = reader.readReal(Params::Imax).value_or(Imax_);
      Vt0_           = reader.readReal(Params::Vt0).value_or(Vt0_);
      Vt1_           = reader.readReal(Params::Vt1).value_or(Vt1_);
      Vt2_           = reader.readReal(Params::Vt2).value_or(Vt2_);
      Vt3_           = reader.readReal(Params::Vt3).value_or(Vt3_);
      Vrec_          = reader.readReal(Params::Vrec).value_or(Vrec_);
      ft0_           = reader.readReal(Params::ft0).value_or(ft0_);
      ft1_           = reader.readReal(Params::ft1).value_or(ft1_);
      ft2_           = reader.readReal(Params::ft2).value_or(ft2_);
      ft3_           = reader.readReal(Params::ft3).value_or(ft3_);
      frec_          = reader.readReal(Params::frec).value_or(frec_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cmpldwg<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return h_.getData()[IR]; });
      monitor_->set(Variable::ii, [this]
                    { return h_.getData()[II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * h_.getData()[IR] + w_.getData()[VI] * h_.getData()[II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * h_.getData()[IR] - w_.getData()[VR] * h_.getData()[II]; });
      monitor_->set(Variable::vload, [this]
                    { return magnitude(y_.getData()[VLR], y_.getData()[VLI]); });
      monitor_->set(Variable::omega_a, [this]
                    { return y_.getData()[OMEGA_A]; });
      monitor_->set(Variable::omega_b, [this]
                    { return y_.getData()[OMEGA_B]; });
      monitor_->set(Variable::omega_c, [this]
                    { return y_.getData()[OMEGA_C]; });
      monitor_->set(Variable::omega_d, [this]
                    { return y_.getData()[OMEGA_D]; });
      monitor_->set(Variable::pdg, [this]
                    { return this->toSystemBase(generationPower()); });
      monitor_->set(Variable::qdg, [this]
                    { return this->toSystemBase(Kdg_ * generationPower()); });
      monitor_->set(Variable::cut, [this]
                    { return y_.getData()[FDG]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cmpldwg<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<CMPLDWG_MANIFEST>({&Tva_, &Tvb_, &Tvc_, &Tvd_});

      const std::array<IdxT, MOTORS>  type{Mtypa_, Mtypb_, Mtypc_, Mtypd_};
      const std::array<RealT, MOTORS> share{FmA_, FmB_, FmC_, FmD_};
      const std::array<RealT, MOTORS> loading{LFma_, LFmb_, LFmc_, LFmd_};
      const std::array<RealT, MOTORS> rs{Rsa_CompPFa_, Rsb_CompPFb_, Rsc_CompPFc_, Rsd_CompPFd_};
      const std::array<RealT, MOTORS> ls{Lsa_Vstalla_, Lsb_Vstallb_, Lsc_Vstallc_, Lsd_Vstalld_};
      const std::array<RealT, MOTORS> lp{Lpa_Rstalla_, Lpb_Rstallb_, Lpc_Rstallc_, Lpd_Rstalld_};
      const std::array<RealT, MOTORS> lpp{Lppa_Xstalla_, Lppb_Xstallb_, Lppc_Xstallc_, Lppd_Xstalld_};
      const std::array<RealT, MOTORS> tpo{Tpoa_Tstalla_, Tpob_Tstallb_, Tpoc_Tstallc_, Tpod_Tstalld_};
      const std::array<RealT, MOTORS> tppo{Tppoa_Frsta_, Tppob_Frstb_, Tppoc_Frstc_, Tppod_Frstd_};
      const std::array<RealT, MOTORS> inertia{Ha_Vrsta_, Hb_Vrstb_, Hc_Vrstc_, Hd_Vrstd_};
      const std::array<RealT, MOTORS> exponent{Etrqa_Trsta_, Etrqb_Trstb_, Etrqc_Trstc_, Etrqd_Trstd_};
      const std::array<RealT, MOTORS> off1{Vtr2a_Vc1offa_, Vtr2b_Vc1offb_, Vtr2c_Vc1offc_, Vtr2d_Vc1offd_};
      const std::array<RealT, MOTORS> off2{Ttr2a_Vc2offa_, Ttr2b_Vc2offb_, Ttr2c_Vc2offc_, Ttr2d_Vc2offd_};
      const std::array<RealT, MOTORS> tth{Trc2a_Ttha_, Trc2b_Tthb_, Trc2c_Tthc_, Trc2d_Tthd_};
      const std::array<RealT, MOTORS> th1{Th1ta_, Th1tb_, Th1tc_, Th1td_};
      const std::array<RealT, MOTORS> th2{Th2ta_, Th2tb_, Th2tc_, Th2td_};
      for (size_t k = 0; k < MOTORS; ++k)
      {
        M3_[k] = static_cast<RealT>(type[k] == 3 && share[k] > ZERO<RealT>);
        M1_[k] = static_cast<RealT>(type[k] == 1 && share[k] > ZERO<RealT>);
        LF_[k] = loading[k];
        Fm_[k] = share[k];

        Xs_[k] = lp[k];
        Tk_[k] = TIME_CONSTANT_MINIMUM<RealT>;
        if (tppo[k] > ZERO<RealT>)
        {
          Xs_[k] = lpp[k];
          Tk_[k] = tppo[k];
        }
        Ra_[k]   = rs[k];
        Tpo_[k]  = M3_[k] * tpo[k] + ONE<RealT> - M3_[k];
        Hm_[k]   = M3_[k] * inertia[k] + ONE<RealT> - M3_[k];
        Etrq_[k] = M3_[k] * exponent[k];
        dXs_[k]  = M3_[k] * (ls[k] - lp[k]);
        dXp_[k]  = M3_[k] * (lp[k] - Xs_[k]);
        Gz_[k]   = M3_[k] * rs[k] / (rs[k] * rs[k] + Xs_[k] * Xs_[k]);
        Bz_[k]   = M3_[k] * Xs_[k] / (rs[k] * rs[k] + Xs_[k] * Xs_[k]);

        Rst_[k] = M1_[k] * lp[k];
        Gst_[k] = M1_[k] * lp[k] / (lp[k] * lp[k] + lpp[k] * lpp[k]);
        Bst_[k] = M1_[k] * lpp[k] / (lp[k] * lp[k] + lpp[k] * lpp[k]);
        Kq_[k]  = ZERO<RealT>;
        if (M1_[k] > ZERO<RealT>)
        {
          Kq_[k] = std::sqrt(ONE<RealT> - rs[k] * rs[k]) / rs[k];
        }
        Vc1_[k] = M1_[k] * off1[k] + ONE<RealT> - M1_[k];
        Vc2_[k] = M1_[k] * off2[k];
        Th1_[k] = M1_[k] * th1[k];
        Th2_[k] = M1_[k] * th2[k] + ONE<RealT> - M1_[k];
        Tth_[k] = M1_[k] * tth[k] + ONE<RealT> - M1_[k];
      }

      Fst_ = ONE<RealT> - FmA_ - FmB_ - FmC_ - FmD_ - Fel_;
      if (std::abs(Fst_) < static_cast<RealT>(1.0e-9))
      {
        Fst_ = ZERO<RealT>;
      }
      P3_  = ONE<RealT> - P1c_ - P2c_;
      Q3_  = ONE<RealT> - Q1c_ - Q2c_;
      Kel_ = std::sqrt(ONE<RealT> - PFel_ * PFel_) / PFel_;
      Kst_ = std::sqrt(ONE<RealT> - PFs_ * PFs_) / PFs_;
      Xt_  = Xxf_ * Tfixhs_ * Tfixhs_;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
