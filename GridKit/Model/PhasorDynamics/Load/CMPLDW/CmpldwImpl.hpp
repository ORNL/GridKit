/**
 * @file CmpldwImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CMPLDW load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDW/Cmpldw.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMPLDW/CmpldwData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a CMPLDW load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cmpldw<scalar_type, index_type>::Cmpldw(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<CmpldwInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Cmpldw<scalar_type, index_type>::~Cmpldw()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      const auto signal_size = Utilities::enum_size<CmpldwExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the CMPLDW configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cmpldw<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cmpldw");

      bus_ports_.verify(checks);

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

      auto check_attached_signal = [&]<CmpldwSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<CmpldwSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::initialize()
    {
      const auto OMEGA_A = static_cast<size_t>(CmpldwInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmpldwInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmpldwInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmpldwInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmpldwInternalVariables::EPPI_A);
      const auto VF_A    = static_cast<size_t>(CmpldwInternalVariables::VF_A);
      const auto TEMP_A  = static_cast<size_t>(CmpldwInternalVariables::TEMP_A);
      const auto OMEGA_B = static_cast<size_t>(CmpldwInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmpldwInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmpldwInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmpldwInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmpldwInternalVariables::EPPI_B);
      const auto VF_B    = static_cast<size_t>(CmpldwInternalVariables::VF_B);
      const auto TEMP_B  = static_cast<size_t>(CmpldwInternalVariables::TEMP_B);
      const auto OMEGA_C = static_cast<size_t>(CmpldwInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmpldwInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmpldwInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmpldwInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmpldwInternalVariables::EPPI_C);
      const auto VF_C    = static_cast<size_t>(CmpldwInternalVariables::VF_C);
      const auto TEMP_C  = static_cast<size_t>(CmpldwInternalVariables::TEMP_C);
      const auto OMEGA_D = static_cast<size_t>(CmpldwInternalVariables::OMEGA_D);
      const auto EPR_D   = static_cast<size_t>(CmpldwInternalVariables::EPR_D);
      const auto EPI_D   = static_cast<size_t>(CmpldwInternalVariables::EPI_D);
      const auto EPPR_D  = static_cast<size_t>(CmpldwInternalVariables::EPPR_D);
      const auto EPPI_D  = static_cast<size_t>(CmpldwInternalVariables::EPPI_D);
      const auto VF_D    = static_cast<size_t>(CmpldwInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmpldwInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmpldwInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmpldwInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmpldwInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmpldwInternalVariables::BS);
      const auto VSR     = static_cast<size_t>(CmpldwInternalVariables::VSR);
      const auto VSI     = static_cast<size_t>(CmpldwInternalVariables::VSI);
      const auto VLR     = static_cast<size_t>(CmpldwInternalVariables::VLR);
      const auto VLI     = static_cast<size_t>(CmpldwInternalVariables::VLI);
      const auto IFR     = static_cast<size_t>(CmpldwInternalVariables::IFR);
      const auto IFI     = static_cast<size_t>(CmpldwInternalVariables::IFI);
      const auto GM_A    = static_cast<size_t>(CmpldwInternalVariables::GM_A);
      const auto BM_A    = static_cast<size_t>(CmpldwInternalVariables::BM_A);
      const auto IR_A    = static_cast<size_t>(CmpldwInternalVariables::IR_A);
      const auto II_A    = static_cast<size_t>(CmpldwInternalVariables::II_A);
      const auto GM_B    = static_cast<size_t>(CmpldwInternalVariables::GM_B);
      const auto BM_B    = static_cast<size_t>(CmpldwInternalVariables::BM_B);
      const auto IR_B    = static_cast<size_t>(CmpldwInternalVariables::IR_B);
      const auto II_B    = static_cast<size_t>(CmpldwInternalVariables::II_B);
      const auto GM_C    = static_cast<size_t>(CmpldwInternalVariables::GM_C);
      const auto BM_C    = static_cast<size_t>(CmpldwInternalVariables::BM_C);
      const auto IR_C    = static_cast<size_t>(CmpldwInternalVariables::IR_C);
      const auto II_C    = static_cast<size_t>(CmpldwInternalVariables::II_C);
      const auto GM_D    = static_cast<size_t>(CmpldwInternalVariables::GM_D);
      const auto BM_D    = static_cast<size_t>(CmpldwInternalVariables::BM_D);
      const auto IR_D    = static_cast<size_t>(CmpldwInternalVariables::IR_D);
      const auto II_D    = static_cast<size_t>(CmpldwInternalVariables::II_D);
      const auto IR      = static_cast<size_t>(CmpldwInternalVariables::IR);
      const auto II      = static_cast<size_t>(CmpldwInternalVariables::II);

      if (!this->verifyAndLog())
      {
        Log::error() << "Cmpldw: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega_a{speed_a_};
      const ScalarT omega_b{speed_b_};
      const ScalarT omega_c{speed_c_};
      const ScalarT omega_d{speed_d_};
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
        Log::error() << "Cmpldw: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      QoA_ = KqA_ * LFma_ - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
      Bf1_ = Fb_ * bf_;

      // Transformer ratio with the low-side bus in the middle of Vmin and Vmax, in steps of the tap
      const ScalarT vhr = vr - Xt_ * this->toComponentBase(ii);
      const ScalarT vhi = vi + Xt_ * this->toComponentBase(ir);
      ScalarT       tap{ONE<RealT>};
      tap = HALF<RealT> * (Vmin_ + Vmax_) * Tfixhs_ / std::sqrt(vhr * vhr + vhi * vhi) + ONE<RealT> - Tfixls_;
      tap = std::clamp(static_cast<RealT>(Tmin_ + step_ * std::round(static_cast<RealT>((tap - Tmin_) / step_))), Tmin_, Tmax_);
      kt_ = ONE<RealT>;
      if (Xxf_ > ZERO<RealT>)
      {
        kt_ = static_cast<RealT>((tap + Tfixls_ - ONE<RealT>) / Tfixhs_);
      }

      const ScalarT vsr = kt_ * vr - kt_ * Xt_ * this->toComponentBase(ii);
      const ScalarT ifi = -this->toComponentBase(ii) / kt_ - (Bss_ + Bf1_) * vsr;
      const ScalarT vsi = kt_ * vi + kt_ * Xt_ * this->toComponentBase(ir);
      const ScalarT ifr = -this->toComponentBase(ir) / kt_ + (Bss_ + Bf1_) * vsi;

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

      const ScalarT vli    = vsi - Rf_ * ifi - Xf_ * ifr;
      const ScalarT vlr    = vsr - Rf_ * ifr + Xf_ * ifi;
      const ScalarT vl     = std::sqrt(vlr * vlr + vli * vli);
      const ScalarT dn_a   = Math::ramp(Vbk_ - vl);
      const ScalarT df     = freq - ONE<RealT>;
      const ScalarT kq     = ONE<RealT> + CmpKqf_ * df;
      const ScalarT up_a   = Math::ramp(vl - Vbk_);
      const ScalarT qr_a   = (QoA_ + Kq1_ * std::exp(Nq1_ * std::log(up_a + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_a + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT kf     = ONE<RealT> + CmpKpf_ * df;
      PoA_                 = static_cast<RealT>(LFma_ / kf - Kp2_ * std::exp(Np2_ * std::log(dn_a + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr_a   = (PoA_ + Kp2_ * std::exp(Np2_ * std::log(dn_a + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT sst_a  = Math::above(pr_a, GstA_ * vl * vl);
      const ScalarT bm_a   = M1A_ * (qr_a / (vl * vl) + sst_a * (BstA_ - qr_a / (vl * vl)));
      const ScalarT gm_a   = M1A_ * (pr_a / (vl * vl) + sst_a * (GstA_ - pr_a / (vl * vl)));
      const ScalarT kcon_a = Math::linseg(vl, Vc2A_, Vc1A_, ONE<RealT>);
      const ScalarT temp_a = RstA_ * kcon_a * kcon_a * vl * vl * (gm_a * gm_a + bm_a * bm_a);
      const ScalarT kon_a  = kcon_a * (ONE<RealT> - Math::linseg(temp_a, Th1A_, Th2A_, ONE<RealT>));
      const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};

      // Impedance of motor A at its initial speed
      const ScalarT na_a = w0 * Tpoa_Tstalla_ * omega_a;
      const ScalarT nb_a = w0 * TkA_ * omega_a;
      const ScalarT ka_a = dXsA_ / (ONE<RealT> + na_a * na_a);
      const ScalarT kb_a = dXpA_ / (ONE<RealT> + nb_a * nb_a);
      const ScalarT rz_a = Rsa_CompPFa_ - na_a * ka_a - nb_a * kb_a;
      const ScalarT xz_a = XsA_ + ka_a + kb_a;

      const ScalarT ii_a   = M3A_ * (vli * rz_a - vlr * xz_a) / (rz_a * rz_a + xz_a * xz_a) + kon_a * (gm_a * vli - bm_a * vlr);
      const ScalarT ir_a   = M3A_ * (vlr * rz_a + vli * xz_a) / (rz_a * rz_a + xz_a * xz_a) + kon_a * (gm_a * vlr + bm_a * vli);
      const ScalarT epr_a  = -ka_a * (ii_a + na_a * ir_a);
      const ScalarT epi_a  = ka_a * (ir_a - na_a * ii_a);
      const ScalarT eppr_a = epr_a - kb_a * (ii_a + nb_a * ir_a);
      const ScalarT eppi_a = epi_a + kb_a * (ir_a - nb_a * ii_a);
      QoB_                 = KqB_ * LFmb_ - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
      const ScalarT dn_b   = Math::ramp(Vbk_ - vl);
      const ScalarT up_b   = Math::ramp(vl - Vbk_);
      const ScalarT qr_b   = (QoB_ + Kq1_ * std::exp(Nq1_ * std::log(up_b + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_b + std::numeric_limits<RealT>::epsilon()))) * kq;
      PoB_                 = static_cast<RealT>(LFmb_ / kf - Kp2_ * std::exp(Np2_ * std::log(dn_b + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr_b   = (PoB_ + Kp2_ * std::exp(Np2_ * std::log(dn_b + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT sst_b  = Math::above(pr_b, GstB_ * vl * vl);
      const ScalarT bm_b   = M1B_ * (qr_b / (vl * vl) + sst_b * (BstB_ - qr_b / (vl * vl)));
      const ScalarT gm_b   = M1B_ * (pr_b / (vl * vl) + sst_b * (GstB_ - pr_b / (vl * vl)));
      const ScalarT kcon_b = Math::linseg(vl, Vc2B_, Vc1B_, ONE<RealT>);
      const ScalarT temp_b = RstB_ * kcon_b * kcon_b * vl * vl * (gm_b * gm_b + bm_b * bm_b);
      const ScalarT kon_b  = kcon_b * (ONE<RealT> - Math::linseg(temp_b, Th1B_, Th2B_, ONE<RealT>));

      // Impedance of motor B at its initial speed
      const ScalarT na_b = w0 * Tpob_Tstallb_ * omega_b;
      const ScalarT nb_b = w0 * TkB_ * omega_b;
      const ScalarT ka_b = dXsB_ / (ONE<RealT> + na_b * na_b);
      const ScalarT kb_b = dXpB_ / (ONE<RealT> + nb_b * nb_b);
      const ScalarT rz_b = Rsb_CompPFb_ - na_b * ka_b - nb_b * kb_b;
      const ScalarT xz_b = XsB_ + ka_b + kb_b;

      const ScalarT ii_b   = M3B_ * (vli * rz_b - vlr * xz_b) / (rz_b * rz_b + xz_b * xz_b) + kon_b * (gm_b * vli - bm_b * vlr);
      const ScalarT ir_b   = M3B_ * (vlr * rz_b + vli * xz_b) / (rz_b * rz_b + xz_b * xz_b) + kon_b * (gm_b * vlr + bm_b * vli);
      const ScalarT epr_b  = -ka_b * (ii_b + na_b * ir_b);
      const ScalarT epi_b  = ka_b * (ir_b - na_b * ii_b);
      const ScalarT eppr_b = epr_b - kb_b * (ii_b + nb_b * ir_b);
      const ScalarT eppi_b = epi_b + kb_b * (ir_b - nb_b * ii_b);
      QoC_                 = KqC_ * LFmc_ - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
      const ScalarT dn_c   = Math::ramp(Vbk_ - vl);
      const ScalarT up_c   = Math::ramp(vl - Vbk_);
      const ScalarT qr_c   = (QoC_ + Kq1_ * std::exp(Nq1_ * std::log(up_c + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_c + std::numeric_limits<RealT>::epsilon()))) * kq;
      PoC_                 = static_cast<RealT>(LFmc_ / kf - Kp2_ * std::exp(Np2_ * std::log(dn_c + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr_c   = (PoC_ + Kp2_ * std::exp(Np2_ * std::log(dn_c + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT sst_c  = Math::above(pr_c, GstC_ * vl * vl);
      const ScalarT bm_c   = M1C_ * (qr_c / (vl * vl) + sst_c * (BstC_ - qr_c / (vl * vl)));
      const ScalarT gm_c   = M1C_ * (pr_c / (vl * vl) + sst_c * (GstC_ - pr_c / (vl * vl)));
      const ScalarT kcon_c = Math::linseg(vl, Vc2C_, Vc1C_, ONE<RealT>);
      const ScalarT temp_c = RstC_ * kcon_c * kcon_c * vl * vl * (gm_c * gm_c + bm_c * bm_c);
      const ScalarT kon_c  = kcon_c * (ONE<RealT> - Math::linseg(temp_c, Th1C_, Th2C_, ONE<RealT>));

      // Impedance of motor C at its initial speed
      const ScalarT na_c = w0 * Tpoc_Tstallc_ * omega_c;
      const ScalarT nb_c = w0 * TkC_ * omega_c;
      const ScalarT ka_c = dXsC_ / (ONE<RealT> + na_c * na_c);
      const ScalarT kb_c = dXpC_ / (ONE<RealT> + nb_c * nb_c);
      const ScalarT rz_c = Rsc_CompPFc_ - na_c * ka_c - nb_c * kb_c;
      const ScalarT xz_c = XsC_ + ka_c + kb_c;

      const ScalarT ii_c   = M3C_ * (vli * rz_c - vlr * xz_c) / (rz_c * rz_c + xz_c * xz_c) + kon_c * (gm_c * vli - bm_c * vlr);
      const ScalarT ir_c   = M3C_ * (vlr * rz_c + vli * xz_c) / (rz_c * rz_c + xz_c * xz_c) + kon_c * (gm_c * vlr + bm_c * vli);
      const ScalarT epr_c  = -ka_c * (ii_c + na_c * ir_c);
      const ScalarT epi_c  = ka_c * (ir_c - na_c * ii_c);
      const ScalarT eppr_c = epr_c - kb_c * (ii_c + nb_c * ir_c);
      const ScalarT eppi_c = epi_c + kb_c * (ir_c - nb_c * ii_c);
      QoD_                 = KqD_ * LFmd_ - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
      const ScalarT dn_d   = Math::ramp(Vbk_ - vl);
      const ScalarT up_d   = Math::ramp(vl - Vbk_);
      const ScalarT qr_d   = (QoD_ + Kq1_ * std::exp(Nq1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kq;
      PoD_                 = static_cast<RealT>(LFmd_ / kf - Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr_d   = (PoD_ + Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT sst_d  = Math::above(pr_d, GstD_ * vl * vl);
      const ScalarT bm_d   = M1D_ * (qr_d / (vl * vl) + sst_d * (BstD_ - qr_d / (vl * vl)));
      const ScalarT gm_d   = M1D_ * (pr_d / (vl * vl) + sst_d * (GstD_ - pr_d / (vl * vl)));
      const ScalarT kcon_d = Math::linseg(vl, Vc2D_, Vc1D_, ONE<RealT>);
      const ScalarT temp_d = RstD_ * kcon_d * kcon_d * vl * vl * (gm_d * gm_d + bm_d * bm_d);
      const ScalarT kon_d  = kcon_d * (ONE<RealT> - Math::linseg(temp_d, Th1D_, Th2D_, ONE<RealT>));

      // Impedance of motor D at its initial speed
      const ScalarT na_d = w0 * Tpod_Tstalld_ * omega_d;
      const ScalarT nb_d = w0 * TkD_ * omega_d;
      const ScalarT ka_d = dXsD_ / (ONE<RealT> + na_d * na_d);
      const ScalarT kb_d = dXpD_ / (ONE<RealT> + nb_d * nb_d);
      const ScalarT rz_d = Rsd_CompPFd_ - na_d * ka_d - nb_d * kb_d;
      const ScalarT xz_d = XsD_ + ka_d + kb_d;

      const ScalarT ii_d   = M3D_ * (vli * rz_d - vlr * xz_d) / (rz_d * rz_d + xz_d * xz_d) + kon_d * (gm_d * vli - bm_d * vlr);
      const ScalarT ir_d   = M3D_ * (vlr * rz_d + vli * xz_d) / (rz_d * rz_d + xz_d * xz_d) + kon_d * (gm_d * vlr + bm_d * vli);
      const ScalarT epr_d  = -ka_d * (ii_d + na_d * ir_d);
      const ScalarT epi_d  = ka_d * (ir_d - na_d * ii_d);
      const ScalarT eppr_d = epr_d - kb_d * (ii_d + nb_d * ir_d);
      const ScalarT eppi_d = epi_d + kb_d * (ir_d - nb_d * ii_d);
      const ScalarT load   = vlr * ifr + vli * ifi;
      Pel0_                = static_cast<RealT>(Fel_ * load);
      const ScalarT fvl    = Math::linseg(vl, Vd2_, Vd1_, ONE<RealT>);
      const ScalarT vs     = Math::max(vl, Vlo_);
      const ScalarT logv   = std::log(vs);
      const ScalarT gsh    = (P1c_ * std::exp(P1e_ * logv) + P2c_ * std::exp(P2e_ * logv) + P3_) / (vs * vs);
      Pst_                 = static_cast<RealT>(Fst_ * load / (gsh * vs * vs * (ONE<RealT> + Pfrq_ * df)));
      Qst_                 = kst_ * Pst_;
      const ScalarT bsh    = (Q1c_ * std::exp(Q1e_ * logv) + Q2c_ * std::exp(Q2e_ * logv) + Q3_) / (vs * vs);
      Bf2_                 = (ONE<RealT> - Fb_) * bf_;
      const ScalarT te_a   = eppr_a * ir_a + eppi_a * ii_a;
      const ScalarT wr_a   = ONE<RealT> + omega_a;
      TloadA_              = static_cast<RealT>(te_a / std::pow(static_cast<RealT>(wr_a), Etrqa_Trsta_));
      const ScalarT te_b   = eppr_b * ir_b + eppi_b * ii_b;
      const ScalarT wr_b   = ONE<RealT> + omega_b;
      TloadB_              = static_cast<RealT>(te_b / std::pow(static_cast<RealT>(wr_b), Etrqb_Trstb_));
      const ScalarT te_c   = eppr_c * ir_c + eppi_c * ii_c;
      const ScalarT wr_c   = ONE<RealT> + omega_c;
      TloadC_              = static_cast<RealT>(te_c / std::pow(static_cast<RealT>(wr_c), Etrqc_Trstc_));
      const ScalarT te_d   = eppr_d * ir_d + eppi_d * ii_d;
      const ScalarT wr_d   = ONE<RealT> + omega_d;
      TloadD_              = static_cast<RealT>(te_d / std::pow(static_cast<RealT>(wr_d), Etrqd_Trstd_));
      WA_                  = static_cast<RealT>(FmA_ * load / LFma_);
      WB_                  = static_cast<RealT>(FmB_ * load / LFmb_);
      WC_                  = static_cast<RealT>(FmC_ * load / LFmc_);
      WD_                  = static_cast<RealT>(FmD_ * load / LFmd_);

      y[OMEGA_A] = speed_a_;
      y[EPR_A]   = epr_a;
      y[EPI_A]   = epi_a;
      y[EPPR_A]  = eppr_a;
      y[EPPI_A]  = eppi_a;
      y[VF_A]    = vl;
      y[TEMP_A]  = temp_a;
      y[OMEGA_B] = speed_b_;
      y[EPR_B]   = epr_b;
      y[EPI_B]   = epi_b;
      y[EPPR_B]  = eppr_b;
      y[EPPI_B]  = eppi_b;
      y[VF_B]    = vl;
      y[TEMP_B]  = temp_b;
      y[OMEGA_C] = speed_c_;
      y[EPR_C]   = epr_c;
      y[EPI_C]   = epi_c;
      y[EPPR_C]  = eppr_c;
      y[EPPI_C]  = eppi_c;
      y[VF_C]    = vl;
      y[TEMP_C]  = temp_c;
      y[OMEGA_D] = speed_d_;
      y[EPR_D]   = epr_d;
      y[EPI_D]   = epi_d;
      y[EPPR_D]  = eppr_d;
      y[EPPI_D]  = eppi_d;
      y[VF_D]    = vl;
      y[TEMP_D]  = temp_d;
      y[FF]      = df;
      y[GEL]     = Pel0_ * fvl / (vs * vs);
      y[GS]      = Pst_ * gsh * (ONE<RealT> + Pfrq_ * df);
      y[BS]      = Qst_ * bsh * (ONE<RealT> + Qfrq_ * df);
      y[VSR]     = vsr;
      y[VSI]     = vsi;
      y[VLR]     = vlr;
      y[VLI]     = vli;
      y[IFR]     = ifr;
      y[IFI]     = ifi;
      y[GM_A]    = gm_a;
      y[BM_A]    = bm_a;
      y[IR_A]    = ir_a;
      y[II_A]    = ii_a;
      y[GM_B]    = gm_b;
      y[BM_B]    = bm_b;
      y[IR_B]    = ir_b;
      y[II_B]    = ii_b;
      y[GM_C]    = gm_c;
      y[BM_C]    = bm_c;
      y[IR_C]    = ir_c;
      y[II_C]    = ii_c;
      y[GM_D]    = gm_d;
      y[BM_D]    = bm_d;
      y[IR_D]    = ir_d;
      y[II_D]    = ii_d;
      y[IR]      = ir_;
      y[II]      = ii_;

      ports_.in.template get<CmpldwSignalInputs::freq>().writeValue(ScalarT{freq_});

      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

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
    int Cmpldw<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA_A = static_cast<size_t>(CmpldwInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmpldwInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmpldwInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmpldwInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmpldwInternalVariables::EPPI_A);
      const auto VF_A    = static_cast<size_t>(CmpldwInternalVariables::VF_A);
      const auto TEMP_A  = static_cast<size_t>(CmpldwInternalVariables::TEMP_A);
      const auto OMEGA_B = static_cast<size_t>(CmpldwInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmpldwInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmpldwInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmpldwInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmpldwInternalVariables::EPPI_B);
      const auto VF_B    = static_cast<size_t>(CmpldwInternalVariables::VF_B);
      const auto TEMP_B  = static_cast<size_t>(CmpldwInternalVariables::TEMP_B);
      const auto OMEGA_C = static_cast<size_t>(CmpldwInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmpldwInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmpldwInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmpldwInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmpldwInternalVariables::EPPI_C);
      const auto VF_C    = static_cast<size_t>(CmpldwInternalVariables::VF_C);
      const auto TEMP_C  = static_cast<size_t>(CmpldwInternalVariables::TEMP_C);
      const auto OMEGA_D = static_cast<size_t>(CmpldwInternalVariables::OMEGA_D);
      const auto EPR_D   = static_cast<size_t>(CmpldwInternalVariables::EPR_D);
      const auto EPI_D   = static_cast<size_t>(CmpldwInternalVariables::EPI_D);
      const auto EPPR_D  = static_cast<size_t>(CmpldwInternalVariables::EPPR_D);
      const auto EPPI_D  = static_cast<size_t>(CmpldwInternalVariables::EPPI_D);
      const auto VF_D    = static_cast<size_t>(CmpldwInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmpldwInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmpldwInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmpldwInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmpldwInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmpldwInternalVariables::BS);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA_A] = true;
      tag_[EPR_A]   = true;
      tag_[EPI_A]   = true;
      tag_[EPPR_A]  = true;
      tag_[EPPI_A]  = true;
      tag_[VF_A]    = true;
      tag_[TEMP_A]  = true;
      tag_[OMEGA_B] = true;
      tag_[EPR_B]   = true;
      tag_[EPI_B]   = true;
      tag_[EPPR_B]  = true;
      tag_[EPPI_B]  = true;
      tag_[VF_B]    = true;
      tag_[TEMP_B]  = true;
      tag_[OMEGA_C] = true;
      tag_[EPR_C]   = true;
      tag_[EPI_C]   = true;
      tag_[EPPR_C]  = true;
      tag_[EPPI_C]  = true;
      tag_[VF_C]    = true;
      tag_[TEMP_C]  = true;
      tag_[OMEGA_D] = true;
      tag_[EPR_D]   = true;
      tag_[EPI_D]   = true;
      tag_[EPPR_D]  = true;
      tag_[EPPI_D]  = true;
      tag_[VF_D]    = true;
      tag_[TEMP_D]  = true;
      tag_[FF]      = true;
      tag_[GEL]     = true;
      tag_[GS]      = true;
      tag_[BS]      = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(CmpldwExternalVariables::FREQ);

      ws_indices_[FREQ] = ports_.in.template get<CmpldwSignalInputs::freq>().signalVariableIndex();

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(CmpldwExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = ports_.in.template get<CmpldwSignalInputs::freq>().readSignal();

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Cmpldw<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[in] ws Signal values.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cmpldw<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto OMEGA_A = static_cast<size_t>(CmpldwInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmpldwInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmpldwInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmpldwInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmpldwInternalVariables::EPPI_A);
      const auto VF_A    = static_cast<size_t>(CmpldwInternalVariables::VF_A);
      const auto TEMP_A  = static_cast<size_t>(CmpldwInternalVariables::TEMP_A);
      const auto OMEGA_B = static_cast<size_t>(CmpldwInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmpldwInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmpldwInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmpldwInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmpldwInternalVariables::EPPI_B);
      const auto VF_B    = static_cast<size_t>(CmpldwInternalVariables::VF_B);
      const auto TEMP_B  = static_cast<size_t>(CmpldwInternalVariables::TEMP_B);
      const auto OMEGA_C = static_cast<size_t>(CmpldwInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmpldwInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmpldwInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmpldwInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmpldwInternalVariables::EPPI_C);
      const auto VF_C    = static_cast<size_t>(CmpldwInternalVariables::VF_C);
      const auto TEMP_C  = static_cast<size_t>(CmpldwInternalVariables::TEMP_C);
      const auto OMEGA_D = static_cast<size_t>(CmpldwInternalVariables::OMEGA_D);
      const auto EPR_D   = static_cast<size_t>(CmpldwInternalVariables::EPR_D);
      const auto EPI_D   = static_cast<size_t>(CmpldwInternalVariables::EPI_D);
      const auto EPPR_D  = static_cast<size_t>(CmpldwInternalVariables::EPPR_D);
      const auto EPPI_D  = static_cast<size_t>(CmpldwInternalVariables::EPPI_D);
      const auto VF_D    = static_cast<size_t>(CmpldwInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmpldwInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmpldwInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmpldwInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmpldwInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmpldwInternalVariables::BS);
      const auto VSR     = static_cast<size_t>(CmpldwInternalVariables::VSR);
      const auto VSI     = static_cast<size_t>(CmpldwInternalVariables::VSI);
      const auto VLR     = static_cast<size_t>(CmpldwInternalVariables::VLR);
      const auto VLI     = static_cast<size_t>(CmpldwInternalVariables::VLI);
      const auto IFR     = static_cast<size_t>(CmpldwInternalVariables::IFR);
      const auto IFI     = static_cast<size_t>(CmpldwInternalVariables::IFI);
      const auto GM_A    = static_cast<size_t>(CmpldwInternalVariables::GM_A);
      const auto BM_A    = static_cast<size_t>(CmpldwInternalVariables::BM_A);
      const auto IR_A    = static_cast<size_t>(CmpldwInternalVariables::IR_A);
      const auto II_A    = static_cast<size_t>(CmpldwInternalVariables::II_A);
      const auto GM_B    = static_cast<size_t>(CmpldwInternalVariables::GM_B);
      const auto BM_B    = static_cast<size_t>(CmpldwInternalVariables::BM_B);
      const auto IR_B    = static_cast<size_t>(CmpldwInternalVariables::IR_B);
      const auto II_B    = static_cast<size_t>(CmpldwInternalVariables::II_B);
      const auto GM_C    = static_cast<size_t>(CmpldwInternalVariables::GM_C);
      const auto BM_C    = static_cast<size_t>(CmpldwInternalVariables::BM_C);
      const auto IR_C    = static_cast<size_t>(CmpldwInternalVariables::IR_C);
      const auto II_C    = static_cast<size_t>(CmpldwInternalVariables::II_C);
      const auto GM_D    = static_cast<size_t>(CmpldwInternalVariables::GM_D);
      const auto BM_D    = static_cast<size_t>(CmpldwInternalVariables::BM_D);
      const auto IR_D    = static_cast<size_t>(CmpldwInternalVariables::IR_D);
      const auto II_D    = static_cast<size_t>(CmpldwInternalVariables::II_D);
      const auto IR      = static_cast<size_t>(CmpldwInternalVariables::IR);
      const auto II      = static_cast<size_t>(CmpldwInternalVariables::II);

      const auto FREQ = static_cast<size_t>(CmpldwExternalVariables::FREQ);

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
      const ScalarT vsr     = y[VSR];
      const ScalarT vsi     = y[VSI];
      const ScalarT vlr     = y[VLR];
      const ScalarT vli     = y[VLI];
      const ScalarT ifr     = y[IFR];
      const ScalarT ifi     = y[IFI];
      const ScalarT gm_a    = y[GM_A];
      const ScalarT bm_a    = y[BM_A];
      const ScalarT ir_a    = y[IR_A];
      const ScalarT ii_a    = y[II_A];
      const ScalarT gm_b    = y[GM_B];
      const ScalarT bm_b    = y[BM_B];
      const ScalarT ir_b    = y[IR_B];
      const ScalarT ii_b    = y[II_B];
      const ScalarT gm_c    = y[GM_C];
      const ScalarT bm_c    = y[BM_C];
      const ScalarT ir_c    = y[IR_C];
      const ScalarT ii_c    = y[II_C];
      const ScalarT gm_d    = y[GM_D];
      const ScalarT bm_d    = y[BM_D];
      const ScalarT ir_d    = y[IR_D];
      const ScalarT ii_d    = y[II_D];
      const ScalarT ir      = y[IR];
      const ScalarT ii      = y[II];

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

      const ScalarT freq = ws[FREQ];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT vl     = std::sqrt(vlr * vlr + vli * vli);
      const ScalarT w0     = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT fr_a   = -(epr_a + dXsA_ * ii_a) / Tpoa_Tstalla_;
      const ScalarT fi_a   = -(epi_a - dXsA_ * ir_a) / Tpoa_Tstalla_;
      const ScalarT te_a   = eppr_a * ir_a + eppi_a * ii_a;
      const ScalarT wr_a   = ONE<RealT> + omega_a;
      const ScalarT tm_a   = TloadA_ * std::exp(HALF<RealT> * Etrqa_Trsta_ * std::log(wr_a * wr_a + std::numeric_limits<RealT>::epsilon()));
      const ScalarT fr_b   = -(epr_b + dXsB_ * ii_b) / Tpob_Tstallb_;
      const ScalarT fi_b   = -(epi_b - dXsB_ * ir_b) / Tpob_Tstallb_;
      const ScalarT te_b   = eppr_b * ir_b + eppi_b * ii_b;
      const ScalarT wr_b   = ONE<RealT> + omega_b;
      const ScalarT tm_b   = TloadB_ * std::exp(HALF<RealT> * Etrqb_Trstb_ * std::log(wr_b * wr_b + std::numeric_limits<RealT>::epsilon()));
      const ScalarT fr_c   = -(epr_c + dXsC_ * ii_c) / Tpoc_Tstallc_;
      const ScalarT fi_c   = -(epi_c - dXsC_ * ir_c) / Tpoc_Tstallc_;
      const ScalarT te_c   = eppr_c * ir_c + eppi_c * ii_c;
      const ScalarT wr_c   = ONE<RealT> + omega_c;
      const ScalarT tm_c   = TloadC_ * std::exp(HALF<RealT> * Etrqc_Trstc_ * std::log(wr_c * wr_c + std::numeric_limits<RealT>::epsilon()));
      const ScalarT fr_d   = -(epr_d + dXsD_ * ii_d) / Tpod_Tstalld_;
      const ScalarT fi_d   = -(epi_d - dXsD_ * ir_d) / Tpod_Tstalld_;
      const ScalarT te_d   = eppr_d * ir_d + eppi_d * ii_d;
      const ScalarT wr_d   = ONE<RealT> + omega_d;
      const ScalarT tm_d   = TloadD_ * std::exp(HALF<RealT> * Etrqd_Trstd_ * std::log(wr_d * wr_d + std::numeric_limits<RealT>::epsilon()));
      const ScalarT kf     = ONE<RealT> + CmpKpf_ * ff;
      const ScalarT kq     = ONE<RealT> + CmpKqf_ * ff;
      const ScalarT up_a   = Math::ramp(vf_a - Vbk_);
      const ScalarT dn_a   = Math::ramp(Vbk_ - vf_a);
      const ScalarT pr_a   = (PoA_ + Kp2_ * std::exp(Np2_ * std::log(dn_a + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT qr_a   = (QoA_ + Kq1_ * std::exp(Nq1_ * std::log(up_a + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_a + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT sst_a  = Math::above(pr_a, GstA_ * vf_a * vf_a);
      const ScalarT kcon_a = Math::linseg(vf_a, Vc2A_, Vc1A_, ONE<RealT>);
      const ScalarT kon_a  = kcon_a * (ONE<RealT> - Math::linseg(temp_a, Th1A_, Th2A_, ONE<RealT>));
      const ScalarT up_b   = Math::ramp(vf_b - Vbk_);
      const ScalarT dn_b   = Math::ramp(Vbk_ - vf_b);
      const ScalarT pr_b   = (PoB_ + Kp2_ * std::exp(Np2_ * std::log(dn_b + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT qr_b   = (QoB_ + Kq1_ * std::exp(Nq1_ * std::log(up_b + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_b + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT sst_b  = Math::above(pr_b, GstB_ * vf_b * vf_b);
      const ScalarT kcon_b = Math::linseg(vf_b, Vc2B_, Vc1B_, ONE<RealT>);
      const ScalarT kon_b  = kcon_b * (ONE<RealT> - Math::linseg(temp_b, Th1B_, Th2B_, ONE<RealT>));
      const ScalarT up_c   = Math::ramp(vf_c - Vbk_);
      const ScalarT dn_c   = Math::ramp(Vbk_ - vf_c);
      const ScalarT pr_c   = (PoC_ + Kp2_ * std::exp(Np2_ * std::log(dn_c + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT qr_c   = (QoC_ + Kq1_ * std::exp(Nq1_ * std::log(up_c + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_c + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT sst_c  = Math::above(pr_c, GstC_ * vf_c * vf_c);
      const ScalarT kcon_c = Math::linseg(vf_c, Vc2C_, Vc1C_, ONE<RealT>);
      const ScalarT kon_c  = kcon_c * (ONE<RealT> - Math::linseg(temp_c, Th1C_, Th2C_, ONE<RealT>));
      const ScalarT up_d   = Math::ramp(vf_d - Vbk_);
      const ScalarT dn_d   = Math::ramp(Vbk_ - vf_d);
      const ScalarT pr_d   = (PoD_ + Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT qr_d   = (QoD_ + Kq1_ * std::exp(Nq1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT sst_d  = Math::above(pr_d, GstD_ * vf_d * vf_d);
      const ScalarT kcon_d = Math::linseg(vf_d, Vc2D_, Vc1D_, ONE<RealT>);
      const ScalarT kon_d  = kcon_d * (ONE<RealT> - Math::linseg(temp_d, Th1D_, Th2D_, ONE<RealT>));
      const ScalarT df     = freq - ONE<RealT>;
      const ScalarT fvl    = Math::linseg(vl, Vd2_, Vd1_, ONE<RealT>);
      const ScalarT vs     = Math::max(vl, Vlo_);
      const ScalarT logv   = std::log(vs);
      const ScalarT gsh    = (P1c_ * std::exp(P1e_ * logv) + P2c_ * std::exp(P2e_ * logv) + P3_) / (vs * vs);
      const ScalarT bsh    = (Q1c_ * std::exp(Q1e_ * logv) + Q2c_ * std::exp(Q2e_ * logv) + Q3_) / (vs * vs);
      const ScalarT gl     = gel + gs;
      const ScalarT bl     = kel_ * gel + bs;
      const ScalarT ilr    = WA_ * ir_a + WB_ * ir_b + WC_ * ir_c + WD_ * ir_d + gl * vlr + bl * vli;
      const ScalarT ili    = WA_ * ii_a + WB_ * ii_b + WC_ * ii_c + WD_ * ii_d + gl * vli - bl * vlr;

      f[OMEGA_A] = -omega_a_dot + (te_a - tm_a) / (TWO<RealT> * HmA_);
      f[EPR_A]   = -epr_a_dot + fr_a - w0 * omega_a * epi_a;
      f[EPI_A]   = -epi_a_dot + fi_a + w0 * omega_a * epr_a;
      f[EPPR_A]  = -eppr_a_dot + fr_a + (epr_a - eppr_a - dXpA_ * ii_a) / TkA_ - w0 * omega_a * eppi_a;
      f[EPPI_A]  = -eppi_a_dot + fi_a + (epi_a - eppi_a + dXpA_ * ir_a) / TkA_ + w0 * omega_a * eppr_a;
      f[VF_A]    = -vf_a_dot + (vl - vf_a) / Tva_;
      f[TEMP_A]  = -temp_a_dot + (RstA_ * kcon_a * kcon_a * vf_a * vf_a * (gm_a * gm_a + bm_a * bm_a) - temp_a) / TthA_;
      f[OMEGA_B] = -omega_b_dot + (te_b - tm_b) / (TWO<RealT> * HmB_);
      f[EPR_B]   = -epr_b_dot + fr_b - w0 * omega_b * epi_b;
      f[EPI_B]   = -epi_b_dot + fi_b + w0 * omega_b * epr_b;
      f[EPPR_B]  = -eppr_b_dot + fr_b + (epr_b - eppr_b - dXpB_ * ii_b) / TkB_ - w0 * omega_b * eppi_b;
      f[EPPI_B]  = -eppi_b_dot + fi_b + (epi_b - eppi_b + dXpB_ * ir_b) / TkB_ + w0 * omega_b * eppr_b;
      f[VF_B]    = -vf_b_dot + (vl - vf_b) / Tvb_;
      f[TEMP_B]  = -temp_b_dot + (RstB_ * kcon_b * kcon_b * vf_b * vf_b * (gm_b * gm_b + bm_b * bm_b) - temp_b) / TthB_;
      f[OMEGA_C] = -omega_c_dot + (te_c - tm_c) / (TWO<RealT> * HmC_);
      f[EPR_C]   = -epr_c_dot + fr_c - w0 * omega_c * epi_c;
      f[EPI_C]   = -epi_c_dot + fi_c + w0 * omega_c * epr_c;
      f[EPPR_C]  = -eppr_c_dot + fr_c + (epr_c - eppr_c - dXpC_ * ii_c) / TkC_ - w0 * omega_c * eppi_c;
      f[EPPI_C]  = -eppi_c_dot + fi_c + (epi_c - eppi_c + dXpC_ * ir_c) / TkC_ + w0 * omega_c * eppr_c;
      f[VF_C]    = -vf_c_dot + (vl - vf_c) / Tvc_;
      f[TEMP_C]  = -temp_c_dot + (RstC_ * kcon_c * kcon_c * vf_c * vf_c * (gm_c * gm_c + bm_c * bm_c) - temp_c) / TthC_;
      f[OMEGA_D] = -omega_d_dot + (te_d - tm_d) / (TWO<RealT> * HmD_);
      f[EPR_D]   = -epr_d_dot + fr_d - w0 * omega_d * epi_d;
      f[EPI_D]   = -epi_d_dot + fi_d + w0 * omega_d * epr_d;
      f[EPPR_D]  = -eppr_d_dot + fr_d + (epr_d - eppr_d - dXpD_ * ii_d) / TkD_ - w0 * omega_d * eppi_d;
      f[EPPI_D]  = -eppi_d_dot + fi_d + (epi_d - eppi_d + dXpD_ * ir_d) / TkD_ + w0 * omega_d * eppr_d;
      f[VF_D]    = -vf_d_dot + (vl - vf_d) / Tvd_;
      f[TEMP_D]  = -temp_d_dot + (RstD_ * kcon_d * kcon_d * vf_d * vf_d * (gm_d * gm_d + bm_d * bm_d) - temp_d) / TthD_;
      f[FF]      = -ff_dot + (df - ff) / Tf_;
      f[GEL]     = -gel_dot + (Pel0_ * fvl / (vs * vs) - gel) / Tg_;
      f[GS]      = -gs_dot + (Pst_ * gsh * (ONE<RealT> + Pfrq_ * df) - gs) / Tg_;
      f[BS]      = -bs_dot + (Qst_ * bsh * (ONE<RealT> + Qfrq_ * df) - bs) / Tg_;
      f[VSR]     = -vsr + kt_ * vr - kt_ * Xt_ * this->toComponentBase(ii);
      f[VSI]     = -vsi + kt_ * vi + kt_ * Xt_ * this->toComponentBase(ir);
      f[VLR]     = -vlr + vsr - Rf_ * ifr + Xf_ * ifi;
      f[VLI]     = -vli + vsi - Rf_ * ifi - Xf_ * ifr;
      f[IFR]     = -ifr + ilr - Bf2_ * vli;
      f[IFI]     = -ifi + ili + Bf2_ * vlr;
      f[GM_A]    = -gm_a + M1A_ * (pr_a / (vf_a * vf_a) + sst_a * (GstA_ - pr_a / (vf_a * vf_a)));
      f[BM_A]    = -bm_a + M1A_ * (qr_a / (vf_a * vf_a) + sst_a * (BstA_ - qr_a / (vf_a * vf_a)));
      f[IR_A]    = -ir_a + GzA_ * (vlr - eppr_a) + BzA_ * (vli - eppi_a) + kon_a * (gm_a * vlr + bm_a * vli);
      f[II_A]    = -ii_a + GzA_ * (vli - eppi_a) - BzA_ * (vlr - eppr_a) + kon_a * (gm_a * vli - bm_a * vlr);
      f[GM_B]    = -gm_b + M1B_ * (pr_b / (vf_b * vf_b) + sst_b * (GstB_ - pr_b / (vf_b * vf_b)));
      f[BM_B]    = -bm_b + M1B_ * (qr_b / (vf_b * vf_b) + sst_b * (BstB_ - qr_b / (vf_b * vf_b)));
      f[IR_B]    = -ir_b + GzB_ * (vlr - eppr_b) + BzB_ * (vli - eppi_b) + kon_b * (gm_b * vlr + bm_b * vli);
      f[II_B]    = -ii_b + GzB_ * (vli - eppi_b) - BzB_ * (vlr - eppr_b) + kon_b * (gm_b * vli - bm_b * vlr);
      f[GM_C]    = -gm_c + M1C_ * (pr_c / (vf_c * vf_c) + sst_c * (GstC_ - pr_c / (vf_c * vf_c)));
      f[BM_C]    = -bm_c + M1C_ * (qr_c / (vf_c * vf_c) + sst_c * (BstC_ - qr_c / (vf_c * vf_c)));
      f[IR_C]    = -ir_c + GzC_ * (vlr - eppr_c) + BzC_ * (vli - eppi_c) + kon_c * (gm_c * vlr + bm_c * vli);
      f[II_C]    = -ii_c + GzC_ * (vli - eppi_c) - BzC_ * (vlr - eppr_c) + kon_c * (gm_c * vli - bm_c * vlr);
      f[GM_D]    = -gm_d + M1D_ * (pr_d / (vf_d * vf_d) + sst_d * (GstD_ - pr_d / (vf_d * vf_d)));
      f[BM_D]    = -bm_d + M1D_ * (qr_d / (vf_d * vf_d) + sst_d * (BstD_ - qr_d / (vf_d * vf_d)));
      f[IR_D]    = -ir_d + GzD_ * (vlr - eppr_d) + BzD_ * (vli - eppi_d) + kon_d * (gm_d * vlr + bm_d * vli);
      f[II_D]    = -ii_d + GzD_ * (vli - eppi_d) - BzD_ * (vlr - eppr_d) + kon_d * (gm_d * vli - bm_d * vlr);
      f[IR]      = -this->toComponentBase(ir) - kt_ * ifr + kt_ * (Bss_ + Bf1_) * vsi;
      f[II]      = -this->toComponentBase(ii) - kt_ * ifi - kt_ * (Bss_ + Bf1_) * vsr;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cmpldw<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(CmpldwInternalVariables::IR);
      const auto II = static_cast<size_t>(CmpldwInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Cmpldw<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cmpldw");
      const Model::ParameterReader    reader(data, "Cmpldw");

      ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_a_ = initial_values.readReal(InitialValue::speed_a).value_or(speed_a_);
      speed_b_ = initial_values.readReal(InitialValue::speed_b).value_or(speed_b_);
      speed_c_ = initial_values.readReal(InitialValue::speed_c).value_or(speed_c_);
      speed_d_ = initial_values.readReal(InitialValue::speed_d).value_or(speed_d_);
      bf_      = initial_values.readReal(InitialValue::bf).value_or(bf_);
      freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);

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

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cmpldw<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::II)]; });
      monitor_->set(Variable::vload, [this]
                    { return std::sqrt(y_.getData()[static_cast<size_t>(CmpldwInternalVariables::VLR)] * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::VLR)] + y_.getData()[static_cast<size_t>(CmpldwInternalVariables::VLI)] * y_.getData()[static_cast<size_t>(CmpldwInternalVariables::VLI)]); });
      monitor_->set(Variable::omega_a, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::OMEGA_A)]; });
      monitor_->set(Variable::omega_b, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::OMEGA_B)]; });
      monitor_->set(Variable::omega_c, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::OMEGA_C)]; });
      monitor_->set(Variable::omega_d, [this]
                    { return y_.getData()[static_cast<size_t>(CmpldwInternalVariables::OMEGA_D)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Cmpldw<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Cmpldw: Tva, Tvb, Tvc, and Tvd below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cmpldw<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tva_ < TIME_CONSTANT_MINIMUM || Tvb_ < TIME_CONSTANT_MINIMUM || Tvc_ < TIME_CONSTANT_MINIMUM || Tvd_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tva_ = std::max(Tva_, TIME_CONSTANT_MINIMUM);
      Tvb_ = std::max(Tvb_, TIME_CONSTANT_MINIMUM);
      Tvc_ = std::max(Tvc_, TIME_CONSTANT_MINIMUM);
      Tvd_ = std::max(Tvd_, TIME_CONSTANT_MINIMUM);

      M3A_ = static_cast<RealT>(Mtypa_ == 3 && FmA_ > ZERO<RealT>);
      M1A_ = static_cast<RealT>(Mtypa_ == 1 && FmA_ > ZERO<RealT>);
      XsA_ = Lpa_Rstalla_;
      TkA_ = static_cast<RealT>(1.0e-3);
      if (Tppoa_Frsta_ > ZERO<RealT>)
      {
        XsA_ = Lppa_Xstalla_;
        TkA_ = Tppoa_Frsta_;
      }
      dXsA_ = M3A_ * (Lsa_Vstalla_ - Lpa_Rstalla_);
      dXpA_ = M3A_ * (Lpa_Rstalla_ - XsA_);
      GzA_  = M3A_ * Rsa_CompPFa_ / (Rsa_CompPFa_ * Rsa_CompPFa_ + XsA_ * XsA_);
      BzA_  = M3A_ * XsA_ / (Rsa_CompPFa_ * Rsa_CompPFa_ + XsA_ * XsA_);
      HmA_  = M3A_ * Ha_Vrsta_ + ONE<RealT> - M3A_;
      GstA_ = M1A_ * Lpa_Rstalla_ / (Lpa_Rstalla_ * Lpa_Rstalla_ + Lppa_Xstalla_ * Lppa_Xstalla_);
      BstA_ = M1A_ * Lppa_Xstalla_ / (Lpa_Rstalla_ * Lpa_Rstalla_ + Lppa_Xstalla_ * Lppa_Xstalla_);
      RstA_ = M1A_ * Lpa_Rstalla_;
      KqA_  = ZERO<RealT>;
      if (M1A_ > ZERO<RealT>)
      {
        KqA_ = std::sqrt(ONE<RealT> - Rsa_CompPFa_ * Rsa_CompPFa_) / Rsa_CompPFa_;
      }
      Vc1A_ = M1A_ * Vtr2a_Vc1offa_ + ONE<RealT> - M1A_;
      Vc2A_ = M1A_ * Ttr2a_Vc2offa_;
      Th1A_ = M1A_ * Th1ta_;
      Th2A_ = M1A_ * Th2ta_ + ONE<RealT> - M1A_;
      TthA_ = M1A_ * Trc2a_Ttha_ + ONE<RealT> - M1A_;
      M3B_  = static_cast<RealT>(Mtypb_ == 3 && FmB_ > ZERO<RealT>);
      M1B_  = static_cast<RealT>(Mtypb_ == 1 && FmB_ > ZERO<RealT>);
      XsB_  = Lpb_Rstallb_;
      TkB_  = static_cast<RealT>(1.0e-3);
      if (Tppob_Frstb_ > ZERO<RealT>)
      {
        XsB_ = Lppb_Xstallb_;
        TkB_ = Tppob_Frstb_;
      }
      dXsB_ = M3B_ * (Lsb_Vstallb_ - Lpb_Rstallb_);
      dXpB_ = M3B_ * (Lpb_Rstallb_ - XsB_);
      GzB_  = M3B_ * Rsb_CompPFb_ / (Rsb_CompPFb_ * Rsb_CompPFb_ + XsB_ * XsB_);
      BzB_  = M3B_ * XsB_ / (Rsb_CompPFb_ * Rsb_CompPFb_ + XsB_ * XsB_);
      HmB_  = M3B_ * Hb_Vrstb_ + ONE<RealT> - M3B_;
      GstB_ = M1B_ * Lpb_Rstallb_ / (Lpb_Rstallb_ * Lpb_Rstallb_ + Lppb_Xstallb_ * Lppb_Xstallb_);
      BstB_ = M1B_ * Lppb_Xstallb_ / (Lpb_Rstallb_ * Lpb_Rstallb_ + Lppb_Xstallb_ * Lppb_Xstallb_);
      RstB_ = M1B_ * Lpb_Rstallb_;
      KqB_  = ZERO<RealT>;
      if (M1B_ > ZERO<RealT>)
      {
        KqB_ = std::sqrt(ONE<RealT> - Rsb_CompPFb_ * Rsb_CompPFb_) / Rsb_CompPFb_;
      }
      Vc1B_ = M1B_ * Vtr2b_Vc1offb_ + ONE<RealT> - M1B_;
      Vc2B_ = M1B_ * Ttr2b_Vc2offb_;
      Th1B_ = M1B_ * Th1tb_;
      Th2B_ = M1B_ * Th2tb_ + ONE<RealT> - M1B_;
      TthB_ = M1B_ * Trc2b_Tthb_ + ONE<RealT> - M1B_;
      M3C_  = static_cast<RealT>(Mtypc_ == 3 && FmC_ > ZERO<RealT>);
      M1C_  = static_cast<RealT>(Mtypc_ == 1 && FmC_ > ZERO<RealT>);
      XsC_  = Lpc_Rstallc_;
      TkC_  = static_cast<RealT>(1.0e-3);
      if (Tppoc_Frstc_ > ZERO<RealT>)
      {
        XsC_ = Lppc_Xstallc_;
        TkC_ = Tppoc_Frstc_;
      }
      dXsC_ = M3C_ * (Lsc_Vstallc_ - Lpc_Rstallc_);
      dXpC_ = M3C_ * (Lpc_Rstallc_ - XsC_);
      GzC_  = M3C_ * Rsc_CompPFc_ / (Rsc_CompPFc_ * Rsc_CompPFc_ + XsC_ * XsC_);
      BzC_  = M3C_ * XsC_ / (Rsc_CompPFc_ * Rsc_CompPFc_ + XsC_ * XsC_);
      HmC_  = M3C_ * Hc_Vrstc_ + ONE<RealT> - M3C_;
      GstC_ = M1C_ * Lpc_Rstallc_ / (Lpc_Rstallc_ * Lpc_Rstallc_ + Lppc_Xstallc_ * Lppc_Xstallc_);
      BstC_ = M1C_ * Lppc_Xstallc_ / (Lpc_Rstallc_ * Lpc_Rstallc_ + Lppc_Xstallc_ * Lppc_Xstallc_);
      RstC_ = M1C_ * Lpc_Rstallc_;
      KqC_  = ZERO<RealT>;
      if (M1C_ > ZERO<RealT>)
      {
        KqC_ = std::sqrt(ONE<RealT> - Rsc_CompPFc_ * Rsc_CompPFc_) / Rsc_CompPFc_;
      }
      Vc1C_ = M1C_ * Vtr2c_Vc1offc_ + ONE<RealT> - M1C_;
      Vc2C_ = M1C_ * Ttr2c_Vc2offc_;
      Th1C_ = M1C_ * Th1tc_;
      Th2C_ = M1C_ * Th2tc_ + ONE<RealT> - M1C_;
      TthC_ = M1C_ * Trc2c_Tthc_ + ONE<RealT> - M1C_;
      M3D_  = static_cast<RealT>(Mtypd_ == 3 && FmD_ > ZERO<RealT>);
      M1D_  = static_cast<RealT>(Mtypd_ == 1 && FmD_ > ZERO<RealT>);
      XsD_  = Lpd_Rstalld_;
      TkD_  = static_cast<RealT>(1.0e-3);
      if (Tppod_Frstd_ > ZERO<RealT>)
      {
        XsD_ = Lppd_Xstalld_;
        TkD_ = Tppod_Frstd_;
      }
      dXsD_ = M3D_ * (Lsd_Vstalld_ - Lpd_Rstalld_);
      dXpD_ = M3D_ * (Lpd_Rstalld_ - XsD_);
      GzD_  = M3D_ * Rsd_CompPFd_ / (Rsd_CompPFd_ * Rsd_CompPFd_ + XsD_ * XsD_);
      BzD_  = M3D_ * XsD_ / (Rsd_CompPFd_ * Rsd_CompPFd_ + XsD_ * XsD_);
      HmD_  = M3D_ * Hd_Vrstd_ + ONE<RealT> - M3D_;
      GstD_ = M1D_ * Lpd_Rstalld_ / (Lpd_Rstalld_ * Lpd_Rstalld_ + Lppd_Xstalld_ * Lppd_Xstalld_);
      BstD_ = M1D_ * Lppd_Xstalld_ / (Lpd_Rstalld_ * Lpd_Rstalld_ + Lppd_Xstalld_ * Lppd_Xstalld_);
      RstD_ = M1D_ * Lpd_Rstalld_;
      KqD_  = ZERO<RealT>;
      if (M1D_ > ZERO<RealT>)
      {
        KqD_ = std::sqrt(ONE<RealT> - Rsd_CompPFd_ * Rsd_CompPFd_) / Rsd_CompPFd_;
      }
      Vc1D_   = M1D_ * Vtr2d_Vc1offd_ + ONE<RealT> - M1D_;
      Vc2D_   = M1D_ * Ttr2d_Vc2offd_;
      Th1D_   = M1D_ * Th1td_;
      Th2D_   = M1D_ * Th2td_ + ONE<RealT> - M1D_;
      TthD_   = M1D_ * Trc2d_Tthd_ + ONE<RealT> - M1D_;
      Tf_     = static_cast<RealT>(0.05);
      Kp2_    = static_cast<RealT>(12.0);
      Np2_    = static_cast<RealT>(3.2);
      Kq1_    = static_cast<RealT>(6.0);
      Nq1_    = static_cast<RealT>(2.0);
      Kq2_    = static_cast<RealT>(11.0);
      Nq2_    = static_cast<RealT>(2.5);
      CmpKpf_ = static_cast<RealT>(1.0);
      CmpKqf_ = static_cast<RealT>(-3.3);
      Vbk_    = static_cast<RealT>(0.86);
      Fst_    = ONE<RealT> - FmA_ - FmB_ - FmC_ - FmD_ - Fel_;
      if (std::abs(Fst_) < static_cast<RealT>(1.0e-9))
      {
        Fst_ = ZERO<RealT>;
      }
      P3_  = ONE<RealT> - P1c_ - P2c_;
      Q3_  = ONE<RealT> - Q1c_ - Q2c_;
      kel_ = std::copysign(std::sqrt(ONE<RealT> - PFel_ * PFel_), PFel_) / std::abs(PFel_);
      kst_ = std::copysign(std::sqrt(ONE<RealT> - PFs_ * PFs_), PFs_) / std::abs(PFs_);
      Tg_  = static_cast<RealT>(1.0e-3);
      Vlo_ = static_cast<RealT>(0.1);
      Xt_  = Xxf_ * Tfixhs_ * Tfixhs_;
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmpldw<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmpldw<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmpldw<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmpldw<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
