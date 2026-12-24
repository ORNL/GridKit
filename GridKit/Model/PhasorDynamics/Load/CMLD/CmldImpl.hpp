/**
 * @file CmldImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CMLD load model.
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
#include <GridKit/Model/PhasorDynamics/Load/CMLD/Cmld.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMLD/CmldData.hpp>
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
     * @brief Construct a CMLD load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cmld<scalar_type, index_type>::Cmld(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<CmldInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Cmld<scalar_type, index_type>::~Cmld()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::allocate()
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

      const auto signal_size = Utilities::enum_size<CmldExternalVariables>();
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
     * @brief Validate the CMLD configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cmld<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cmld");

      bus_ports_.verify(checks);

      checks.check(LTC_ == 0 || LTC_ == static_cast<IdxT>(-1), "LTC must be 0, a fixed tap, or -1, the tap set at initialization; a moving tap is not modeled");
      checks.check(Step_ > ZERO<RealT> && Tmin_ < Tmax_, "Step must be positive, and Tmin less than Tmax");
      checks.check(Tmin_ + Tfixls_ > ONE<RealT>, "Tmin + Tfixls must exceed 1");
      checks.check(ZERO<RealT> < Vmin_ && Vmin_ <= Vmax_, "Vmin must be positive and must not exceed Vmax");
      checks.check(Tfixhs_ > ZERO<RealT> && Tfixls_ > ZERO<RealT>, "Tfixhs and Tfixls must be positive");
      checks.check(Fb_ <= ONE<RealT>, "Fb must not exceed 1");
      checks.check(Fst_ >= ZERO<RealT>, "the sum of FmA, FmB, FmC, FmD, and Fel must not exceed 1");
      checks.check(ZERO<RealT> < Vd2_ && Vd2_ < Vd1_, "Vd2 must be positive and less than Vd1");
      checks.check(ZERO<RealT> < std::abs(PFel_) && std::abs(PFel_) <= ONE<RealT> && ZERO<RealT> < std::abs(PFs_) && std::abs(PFs_) <= ONE<RealT>, "PFel and PFs must be nonzero and between -1 and 1");
      checks.check(Fel_ == ZERO<RealT> || Frcel_ == ONE<RealT>, "Frcel must be 1; partial recovery is not modeled");
      checks.check(MtypA_ == 3, "MtypA must be 3");
      checks.check(LFmA_ > ZERO<RealT>, "LFmA must be positive");
      checks.check(ZERO<RealT> < LpA_ && LpA_ < LsA_, "LpA must be positive and less than LsA");
      checks.check(TppoA_ == ZERO<RealT> || (ZERO<RealT> < LppA_ && LppA_ <= LpA_), "LppA must be positive and must not exceed LpA with a double cage");
      checks.check(TpoA_ > ZERO<RealT> && HA_ > ZERO<RealT>, "TpoA and HA must be positive");
      checks.check(FmA_ == ZERO<RealT> || (Ftr1A_ == ZERO<RealT> && Ftrt2A_ == ZERO<RealT>), "Ftr1A and Ftrt2A must be 0; tripping is not modeled");
      checks.check(MtypB_ == 3, "MtypB must be 3");
      checks.check(LFmB_ > ZERO<RealT>, "LFmB must be positive");
      checks.check(ZERO<RealT> < LpB_ && LpB_ < LsB_, "LpB must be positive and less than LsB");
      checks.check(TppoB_ == ZERO<RealT> || (ZERO<RealT> < LppB_ && LppB_ <= LpB_), "LppB must be positive and must not exceed LpB with a double cage");
      checks.check(TpoB_ > ZERO<RealT> && HB_ > ZERO<RealT>, "TpoB and HB must be positive");
      checks.check(FmB_ == ZERO<RealT> || (Ftr1B_ == ZERO<RealT> && Ftrt2B_ == ZERO<RealT>), "Ftr1B and Ftrt2B must be 0; tripping is not modeled");
      checks.check(MtypC_ == 3, "MtypC must be 3");
      checks.check(LFmC_ > ZERO<RealT>, "LFmC must be positive");
      checks.check(ZERO<RealT> < LpC_ && LpC_ < LsC_, "LpC must be positive and less than LsC");
      checks.check(TppoC_ == ZERO<RealT> || (ZERO<RealT> < LppC_ && LppC_ <= LpC_), "LppC must be positive and must not exceed LpC with a double cage");
      checks.check(TpoC_ > ZERO<RealT> && HC_ > ZERO<RealT>, "TpoC and HC must be positive");
      checks.check(FmC_ == ZERO<RealT> || (Ftr1C_ == ZERO<RealT> && Ftrt2C_ == ZERO<RealT>), "Ftr1C and Ftrt2C must be 0; tripping is not modeled");
      checks.check(CompLF_ > ZERO<RealT>, "CompLF must be positive");
      checks.check(ZERO<RealT> < CompPF_ && CompPF_ <= ONE<RealT>, "CompPF must be positive and not above 1");
      checks.check(Xstall_ > ZERO<RealT>, "Xstall must be positive");
      checks.check(FmD_ == ZERO<RealT> || Tstall_ >= static_cast<RealT>(9999.0), "Tstall must be at least 9999; stalling is not modeled");
      checks.check(Np1_ > ZERO<RealT> && Np2_ > ZERO<RealT> && Nq1_ > ZERO<RealT> && Nq2_ > ZERO<RealT>, "Np1, Np2, Nq1, and Nq2 must be positive");
      checks.check(ZERO<RealT> < Vbk_ && Vbk_ < ONE<RealT>, "the breakdown voltage adjusted by LFadj must be between 0 and 1");
      checks.check(Vc2off_ < Vc1off_, "Vc2off must be less than Vc1off");
      checks.check(FmD_ == ZERO<RealT> || (Vc1on_ == Vc1off_ && Vc2on_ == Vc2off_), "Vc1on and Vc2on must equal Vc1off and Vc2off; contactor hysteresis is not modeled");
      checks.check(Tth_ > ZERO<RealT>, "Tth must be positive");
      checks.check(ZERO<RealT> < Th1t_ && Th1t_ < Th2t_, "Th1t must be positive and less than Th2t");
      checks.check(FmD_ == ZERO<RealT> || Fuvr_ == ZERO<RealT>, "Fuvr must be 0; undervoltage relays are not modeled");

      auto check_attached_signal = [&]<CmldSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<CmldSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::initialize()
    {
      const auto OMEGA_A = static_cast<size_t>(CmldInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmldInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmldInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmldInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmldInternalVariables::EPPI_A);
      const auto OMEGA_B = static_cast<size_t>(CmldInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmldInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmldInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmldInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmldInternalVariables::EPPI_B);
      const auto OMEGA_C = static_cast<size_t>(CmldInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmldInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmldInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmldInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmldInternalVariables::EPPI_C);
      const auto VF_D    = static_cast<size_t>(CmldInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmldInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmldInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmldInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmldInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmldInternalVariables::BS);
      const auto VSR     = static_cast<size_t>(CmldInternalVariables::VSR);
      const auto VSI     = static_cast<size_t>(CmldInternalVariables::VSI);
      const auto VLR     = static_cast<size_t>(CmldInternalVariables::VLR);
      const auto VLI     = static_cast<size_t>(CmldInternalVariables::VLI);
      const auto IFR     = static_cast<size_t>(CmldInternalVariables::IFR);
      const auto IFI     = static_cast<size_t>(CmldInternalVariables::IFI);
      const auto IR_A    = static_cast<size_t>(CmldInternalVariables::IR_A);
      const auto II_A    = static_cast<size_t>(CmldInternalVariables::II_A);
      const auto IR_B    = static_cast<size_t>(CmldInternalVariables::IR_B);
      const auto II_B    = static_cast<size_t>(CmldInternalVariables::II_B);
      const auto IR_C    = static_cast<size_t>(CmldInternalVariables::IR_C);
      const auto II_C    = static_cast<size_t>(CmldInternalVariables::II_C);
      const auto GM_D    = static_cast<size_t>(CmldInternalVariables::GM_D);
      const auto BM_D    = static_cast<size_t>(CmldInternalVariables::BM_D);
      const auto IR_D    = static_cast<size_t>(CmldInternalVariables::IR_D);
      const auto II_D    = static_cast<size_t>(CmldInternalVariables::II_D);
      const auto IR      = static_cast<size_t>(CmldInternalVariables::IR);
      const auto II      = static_cast<size_t>(CmldInternalVariables::II);

      if (!this->verifyAndLog())
      {
        Log::error() << "Cmld: cannot initialize with invalid configuration\n";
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
        Log::error() << "Cmld: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};

      // Impedance of motor A at its initial speed
      const ScalarT na_a = w0 * TpoA_ * omega_a;
      const ScalarT nb_a = w0 * TkA_ * omega_a;
      const ScalarT ka_a = dXsA_ / (ONE<RealT> + na_a * na_a);
      const ScalarT kb_a = dXpA_ / (ONE<RealT> + nb_a * nb_a);
      const ScalarT rz_a = RaA_ - na_a * ka_a - nb_a * kb_a;
      const ScalarT xz_a = XsA_ + ka_a + kb_a;

      Bf1_ = Fb_ * bf_;

      // Transformer ratio with the low-side bus in the middle of Vmin and Vmax, in steps of the tap
      const ScalarT vhr = vr - Xt_ * this->toComponentBase(ii);
      const ScalarT vhi = vi + Xt_ * this->toComponentBase(ir);
      ScalarT       tap{ONE<RealT>};
      if (LTC_ == static_cast<IdxT>(-1))
      {
        tap = HALF<RealT> * (Vmin_ + Vmax_) * Tfixhs_ / std::sqrt(vhr * vhr + vhi * vhi) + ONE<RealT> - Tfixls_;
        tap = std::clamp(static_cast<RealT>(Tmin_ + Step_ * std::round(static_cast<RealT>((tap - Tmin_) / Step_))), Tmin_, Tmax_);
      }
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
      const ScalarT ii_a   = MA_ * (vli * rz_a - vlr * xz_a) / (rz_a * rz_a + xz_a * xz_a);
      const ScalarT ir_a   = MA_ * (vlr * rz_a + vli * xz_a) / (rz_a * rz_a + xz_a * xz_a);
      const ScalarT epr_a  = -ka_a * (ii_a + na_a * ir_a);
      const ScalarT epi_a  = ka_a * (ir_a - na_a * ii_a);
      const ScalarT eppr_a = epr_a - kb_a * (ii_a + nb_a * ir_a);
      const ScalarT eppi_a = epi_a + kb_a * (ir_a - nb_a * ii_a);

      // Impedance of motor B at its initial speed
      const ScalarT na_b = w0 * TpoB_ * omega_b;
      const ScalarT nb_b = w0 * TkB_ * omega_b;
      const ScalarT ka_b = dXsB_ / (ONE<RealT> + na_b * na_b);
      const ScalarT kb_b = dXpB_ / (ONE<RealT> + nb_b * nb_b);
      const ScalarT rz_b = RaB_ - na_b * ka_b - nb_b * kb_b;
      const ScalarT xz_b = XsB_ + ka_b + kb_b;

      const ScalarT ii_b   = MB_ * (vli * rz_b - vlr * xz_b) / (rz_b * rz_b + xz_b * xz_b);
      const ScalarT ir_b   = MB_ * (vlr * rz_b + vli * xz_b) / (rz_b * rz_b + xz_b * xz_b);
      const ScalarT epr_b  = -ka_b * (ii_b + na_b * ir_b);
      const ScalarT epi_b  = ka_b * (ir_b - na_b * ii_b);
      const ScalarT eppr_b = epr_b - kb_b * (ii_b + nb_b * ir_b);
      const ScalarT eppi_b = epi_b + kb_b * (ir_b - nb_b * ii_b);

      // Impedance of motor C at its initial speed
      const ScalarT na_c = w0 * TpoC_ * omega_c;
      const ScalarT nb_c = w0 * TkC_ * omega_c;
      const ScalarT ka_c = dXsC_ / (ONE<RealT> + na_c * na_c);
      const ScalarT kb_c = dXpC_ / (ONE<RealT> + nb_c * nb_c);
      const ScalarT rz_c = RaC_ - na_c * ka_c - nb_c * kb_c;
      const ScalarT xz_c = XsC_ + ka_c + kb_c;

      const ScalarT ii_c   = MC_ * (vli * rz_c - vlr * xz_c) / (rz_c * rz_c + xz_c * xz_c);
      const ScalarT ir_c   = MC_ * (vlr * rz_c + vli * xz_c) / (rz_c * rz_c + xz_c * xz_c);
      const ScalarT epr_c  = -ka_c * (ii_c + na_c * ir_c);
      const ScalarT epi_c  = ka_c * (ir_c - na_c * ii_c);
      const ScalarT eppr_c = epr_c - kb_c * (ii_c + nb_c * ir_c);
      const ScalarT eppi_c = epi_c + kb_c * (ir_c - nb_c * ii_c);
      const ScalarT vl     = std::sqrt(vlr * vlr + vli * vli);
      QoD_                 = KqD_ * CompLF_ - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
      const ScalarT dn_d   = Math::ramp(Vbk_ - vl);
      const ScalarT df     = freq - ONE<RealT>;
      const ScalarT kq     = ONE<RealT> + CmpKqf_ * df;
      const ScalarT up_d   = Math::ramp(vl - Vbk_);
      const ScalarT qr_d   = (QoD_ + Kq1_ * std::exp(Nq1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT kf     = ONE<RealT> + CmpKpf_ * df;
      PoD_                 = static_cast<RealT>(CompLF_ / kf - Kp1_ * std::exp(Np1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) - Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr_d   = (PoD_ + Kp1_ * std::exp(Np1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT sst_d  = Math::above(pr_d, GstD_ * vl * vl);
      const ScalarT bm_d   = MD_ * (qr_d / (vl * vl) + sst_d * (BstD_ - qr_d / (vl * vl)));
      const ScalarT gm_d   = MD_ * (pr_d / (vl * vl) + sst_d * (GstD_ - pr_d / (vl * vl)));
      const ScalarT kcon_d = Math::linseg(vl, Vc2off_, Vc1off_, ONE<RealT>);
      const ScalarT temp_d = Rstall_ * kcon_d * kcon_d * vl * vl * (gm_d * gm_d + bm_d * bm_d);
      const ScalarT load   = vlr * ifr + vli * ifi;
      Pel0_                = static_cast<RealT>(Fel_ * load);
      const ScalarT fvl    = Math::linseg(vl, Vd2_, Vd1_, ONE<RealT>);
      const ScalarT vs     = Math::max(vl, Vlo_);
      const ScalarT logv   = std::log(vs);
      const ScalarT gsh    = (P1c_ * std::exp(P1e_ * logv) + P2c_ * std::exp(P2e_ * logv) + P3_) / (vs * vs);
      Pst_                 = static_cast<RealT>(Fst_ * load / (gsh * vs * vs * (ONE<RealT> + Pfrq_ * df)));
      Qst_                 = kst_ * Pst_;
      const ScalarT bsh    = (Q1c_ * std::exp(Q1e_ * logv) + Q2c_ * std::exp(Q2e_ * logv) + Q3_) / (vs * vs);
      const ScalarT kon_d  = kcon_d * (ONE<RealT> - Math::linseg(temp_d, Th1t_, Th2t_, ONE<RealT>));
      Bf2_                 = (ONE<RealT> - Fb_) * bf_;
      const ScalarT te_a   = eppr_a * ir_a + eppi_a * ii_a;
      const ScalarT wr_a   = ONE<RealT> + omega_a;
      TloadA_              = static_cast<RealT>(te_a / std::pow(static_cast<RealT>(wr_a), etrqA_));
      const ScalarT te_b   = eppr_b * ir_b + eppi_b * ii_b;
      const ScalarT wr_b   = ONE<RealT> + omega_b;
      TloadB_              = static_cast<RealT>(te_b / std::pow(static_cast<RealT>(wr_b), etrqB_));
      const ScalarT te_c   = eppr_c * ir_c + eppi_c * ii_c;
      const ScalarT wr_c   = ONE<RealT> + omega_c;
      TloadC_              = static_cast<RealT>(te_c / std::pow(static_cast<RealT>(wr_c), etrqC_));
      WA_                  = static_cast<RealT>(FmA_ * load / LFmA_);
      WB_                  = static_cast<RealT>(FmB_ * load / LFmB_);
      WC_                  = static_cast<RealT>(FmC_ * load / LFmC_);
      WD_                  = static_cast<RealT>(FmD_ * load / CompLF_);

      y[OMEGA_A] = speed_a_;
      y[EPR_A]   = epr_a;
      y[EPI_A]   = epi_a;
      y[EPPR_A]  = eppr_a;
      y[EPPI_A]  = eppi_a;
      y[OMEGA_B] = speed_b_;
      y[EPR_B]   = epr_b;
      y[EPI_B]   = epi_b;
      y[EPPR_B]  = eppr_b;
      y[EPPI_B]  = eppi_b;
      y[OMEGA_C] = speed_c_;
      y[EPR_C]   = epr_c;
      y[EPI_C]   = epi_c;
      y[EPPR_C]  = eppr_c;
      y[EPPI_C]  = eppi_c;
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
      y[IR_A]    = ir_a;
      y[II_A]    = ii_a;
      y[IR_B]    = ir_b;
      y[II_B]    = ii_b;
      y[IR_C]    = ir_c;
      y[II_C]    = ii_c;
      y[GM_D]    = gm_d;
      y[BM_D]    = bm_d;
      y[IR_D]    = kon_d * (gm_d * vlr + bm_d * vli);
      y[II_D]    = kon_d * (gm_d * vli - bm_d * vlr);
      y[IR]      = ir_;
      y[II]      = ii_;

      ports_.in.template get<CmldSignalInputs::freq>().writeValue(ScalarT{freq_});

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
    int Cmld<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA_A = static_cast<size_t>(CmldInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmldInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmldInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmldInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmldInternalVariables::EPPI_A);
      const auto OMEGA_B = static_cast<size_t>(CmldInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmldInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmldInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmldInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmldInternalVariables::EPPI_B);
      const auto OMEGA_C = static_cast<size_t>(CmldInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmldInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmldInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmldInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmldInternalVariables::EPPI_C);
      const auto VF_D    = static_cast<size_t>(CmldInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmldInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmldInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmldInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmldInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmldInternalVariables::BS);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA_A] = true;
      tag_[EPR_A]   = true;
      tag_[EPI_A]   = true;
      tag_[EPPR_A]  = true;
      tag_[EPPI_A]  = true;
      tag_[OMEGA_B] = true;
      tag_[EPR_B]   = true;
      tag_[EPI_B]   = true;
      tag_[EPPR_B]  = true;
      tag_[EPPI_B]  = true;
      tag_[OMEGA_C] = true;
      tag_[EPR_C]   = true;
      tag_[EPI_C]   = true;
      tag_[EPPR_C]  = true;
      tag_[EPPI_C]  = true;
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
    int Cmld<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(CmldExternalVariables::FREQ);

      ws_indices_[FREQ] = ports_.in.template get<CmldSignalInputs::freq>().signalVariableIndex();

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(CmldExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = ports_.in.template get<CmldSignalInputs::freq>().readSignal();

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
    const Model::VariableMonitorBase* Cmld<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Cmld<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto OMEGA_A = static_cast<size_t>(CmldInternalVariables::OMEGA_A);
      const auto EPR_A   = static_cast<size_t>(CmldInternalVariables::EPR_A);
      const auto EPI_A   = static_cast<size_t>(CmldInternalVariables::EPI_A);
      const auto EPPR_A  = static_cast<size_t>(CmldInternalVariables::EPPR_A);
      const auto EPPI_A  = static_cast<size_t>(CmldInternalVariables::EPPI_A);
      const auto OMEGA_B = static_cast<size_t>(CmldInternalVariables::OMEGA_B);
      const auto EPR_B   = static_cast<size_t>(CmldInternalVariables::EPR_B);
      const auto EPI_B   = static_cast<size_t>(CmldInternalVariables::EPI_B);
      const auto EPPR_B  = static_cast<size_t>(CmldInternalVariables::EPPR_B);
      const auto EPPI_B  = static_cast<size_t>(CmldInternalVariables::EPPI_B);
      const auto OMEGA_C = static_cast<size_t>(CmldInternalVariables::OMEGA_C);
      const auto EPR_C   = static_cast<size_t>(CmldInternalVariables::EPR_C);
      const auto EPI_C   = static_cast<size_t>(CmldInternalVariables::EPI_C);
      const auto EPPR_C  = static_cast<size_t>(CmldInternalVariables::EPPR_C);
      const auto EPPI_C  = static_cast<size_t>(CmldInternalVariables::EPPI_C);
      const auto VF_D    = static_cast<size_t>(CmldInternalVariables::VF_D);
      const auto TEMP_D  = static_cast<size_t>(CmldInternalVariables::TEMP_D);
      const auto FF      = static_cast<size_t>(CmldInternalVariables::FF);
      const auto GEL     = static_cast<size_t>(CmldInternalVariables::GEL);
      const auto GS      = static_cast<size_t>(CmldInternalVariables::GS);
      const auto BS      = static_cast<size_t>(CmldInternalVariables::BS);
      const auto VSR     = static_cast<size_t>(CmldInternalVariables::VSR);
      const auto VSI     = static_cast<size_t>(CmldInternalVariables::VSI);
      const auto VLR     = static_cast<size_t>(CmldInternalVariables::VLR);
      const auto VLI     = static_cast<size_t>(CmldInternalVariables::VLI);
      const auto IFR     = static_cast<size_t>(CmldInternalVariables::IFR);
      const auto IFI     = static_cast<size_t>(CmldInternalVariables::IFI);
      const auto IR_A    = static_cast<size_t>(CmldInternalVariables::IR_A);
      const auto II_A    = static_cast<size_t>(CmldInternalVariables::II_A);
      const auto IR_B    = static_cast<size_t>(CmldInternalVariables::IR_B);
      const auto II_B    = static_cast<size_t>(CmldInternalVariables::II_B);
      const auto IR_C    = static_cast<size_t>(CmldInternalVariables::IR_C);
      const auto II_C    = static_cast<size_t>(CmldInternalVariables::II_C);
      const auto GM_D    = static_cast<size_t>(CmldInternalVariables::GM_D);
      const auto BM_D    = static_cast<size_t>(CmldInternalVariables::BM_D);
      const auto IR_D    = static_cast<size_t>(CmldInternalVariables::IR_D);
      const auto II_D    = static_cast<size_t>(CmldInternalVariables::II_D);
      const auto IR      = static_cast<size_t>(CmldInternalVariables::IR);
      const auto II      = static_cast<size_t>(CmldInternalVariables::II);

      const auto FREQ = static_cast<size_t>(CmldExternalVariables::FREQ);

      const ScalarT omega_a = y[OMEGA_A];
      const ScalarT epr_a   = y[EPR_A];
      const ScalarT epi_a   = y[EPI_A];
      const ScalarT eppr_a  = y[EPPR_A];
      const ScalarT eppi_a  = y[EPPI_A];
      const ScalarT omega_b = y[OMEGA_B];
      const ScalarT epr_b   = y[EPR_B];
      const ScalarT epi_b   = y[EPI_B];
      const ScalarT eppr_b  = y[EPPR_B];
      const ScalarT eppi_b  = y[EPPI_B];
      const ScalarT omega_c = y[OMEGA_C];
      const ScalarT epr_c   = y[EPR_C];
      const ScalarT epi_c   = y[EPI_C];
      const ScalarT eppr_c  = y[EPPR_C];
      const ScalarT eppi_c  = y[EPPI_C];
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
      const ScalarT ir_a    = y[IR_A];
      const ScalarT ii_a    = y[II_A];
      const ScalarT ir_b    = y[IR_B];
      const ScalarT ii_b    = y[II_B];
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
      const ScalarT omega_b_dot = yp[OMEGA_B];
      const ScalarT epr_b_dot   = yp[EPR_B];
      const ScalarT epi_b_dot   = yp[EPI_B];
      const ScalarT eppr_b_dot  = yp[EPPR_B];
      const ScalarT eppi_b_dot  = yp[EPPI_B];
      const ScalarT omega_c_dot = yp[OMEGA_C];
      const ScalarT epr_c_dot   = yp[EPR_C];
      const ScalarT epi_c_dot   = yp[EPI_C];
      const ScalarT eppr_c_dot  = yp[EPPR_C];
      const ScalarT eppi_c_dot  = yp[EPPI_C];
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
      const ScalarT fr_a   = -(epr_a + dXsA_ * ii_a) / TpoA_;
      const ScalarT fi_a   = -(epi_a - dXsA_ * ir_a) / TpoA_;
      const ScalarT te_a   = eppr_a * ir_a + eppi_a * ii_a;
      const ScalarT wr_a   = ONE<RealT> + omega_a;
      const ScalarT tm_a   = TloadA_ * std::exp(HALF<RealT> * etrqA_ * std::log(wr_a * wr_a + std::numeric_limits<RealT>::epsilon()));
      const ScalarT fr_b   = -(epr_b + dXsB_ * ii_b) / TpoB_;
      const ScalarT fi_b   = -(epi_b - dXsB_ * ir_b) / TpoB_;
      const ScalarT te_b   = eppr_b * ir_b + eppi_b * ii_b;
      const ScalarT wr_b   = ONE<RealT> + omega_b;
      const ScalarT tm_b   = TloadB_ * std::exp(HALF<RealT> * etrqB_ * std::log(wr_b * wr_b + std::numeric_limits<RealT>::epsilon()));
      const ScalarT fr_c   = -(epr_c + dXsC_ * ii_c) / TpoC_;
      const ScalarT fi_c   = -(epi_c - dXsC_ * ir_c) / TpoC_;
      const ScalarT te_c   = eppr_c * ir_c + eppi_c * ii_c;
      const ScalarT wr_c   = ONE<RealT> + omega_c;
      const ScalarT tm_c   = TloadC_ * std::exp(HALF<RealT> * etrqC_ * std::log(wr_c * wr_c + std::numeric_limits<RealT>::epsilon()));
      const ScalarT kf     = ONE<RealT> + CmpKpf_ * ff;
      const ScalarT kq     = ONE<RealT> + CmpKqf_ * ff;
      const ScalarT up_d   = Math::ramp(vf_d - Vbk_);
      const ScalarT dn_d   = Math::ramp(Vbk_ - vf_d);
      const ScalarT pr_d   = (PoD_ + Kp1_ * std::exp(Np1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kp2_ * std::exp(Np2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kf;
      const ScalarT qr_d   = (QoD_ + Kq1_ * std::exp(Nq1_ * std::log(up_d + std::numeric_limits<RealT>::epsilon())) + Kq2_ * std::exp(Nq2_ * std::log(dn_d + std::numeric_limits<RealT>::epsilon()))) * kq;
      const ScalarT sst_d  = Math::above(pr_d, GstD_ * vf_d * vf_d);
      const ScalarT kcon_d = Math::linseg(vf_d, Vc2off_, Vc1off_, ONE<RealT>);
      const ScalarT kon_d  = kcon_d * (ONE<RealT> - Math::linseg(temp_d, Th1t_, Th2t_, ONE<RealT>));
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

      f[OMEGA_A] = -omega_a_dot + (te_a - tm_a) / (TWO<RealT> * HA_);
      f[EPR_A]   = -epr_a_dot + fr_a - w0 * omega_a * epi_a;
      f[EPI_A]   = -epi_a_dot + fi_a + w0 * omega_a * epr_a;
      f[EPPR_A]  = -eppr_a_dot + fr_a + (epr_a - eppr_a - dXpA_ * ii_a) / TkA_ - w0 * omega_a * eppi_a;
      f[EPPI_A]  = -eppi_a_dot + fi_a + (epi_a - eppi_a + dXpA_ * ir_a) / TkA_ + w0 * omega_a * eppr_a;
      f[OMEGA_B] = -omega_b_dot + (te_b - tm_b) / (TWO<RealT> * HB_);
      f[EPR_B]   = -epr_b_dot + fr_b - w0 * omega_b * epi_b;
      f[EPI_B]   = -epi_b_dot + fi_b + w0 * omega_b * epr_b;
      f[EPPR_B]  = -eppr_b_dot + fr_b + (epr_b - eppr_b - dXpB_ * ii_b) / TkB_ - w0 * omega_b * eppi_b;
      f[EPPI_B]  = -eppi_b_dot + fi_b + (epi_b - eppi_b + dXpB_ * ir_b) / TkB_ + w0 * omega_b * eppr_b;
      f[OMEGA_C] = -omega_c_dot + (te_c - tm_c) / (TWO<RealT> * HC_);
      f[EPR_C]   = -epr_c_dot + fr_c - w0 * omega_c * epi_c;
      f[EPI_C]   = -epi_c_dot + fi_c + w0 * omega_c * epr_c;
      f[EPPR_C]  = -eppr_c_dot + fr_c + (epr_c - eppr_c - dXpC_ * ii_c) / TkC_ - w0 * omega_c * eppi_c;
      f[EPPI_C]  = -eppi_c_dot + fi_c + (epi_c - eppi_c + dXpC_ * ir_c) / TkC_ + w0 * omega_c * eppr_c;
      f[VF_D]    = -vf_d_dot + (vl - vf_d) / Tv_;
      f[TEMP_D]  = -temp_d_dot + (Rstall_ * kcon_d * kcon_d * vf_d * vf_d * (gm_d * gm_d + bm_d * bm_d) - temp_d) / Tth_;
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
      f[IR_A]    = -ir_a + GzA_ * (vlr - eppr_a) + BzA_ * (vli - eppi_a);
      f[II_A]    = -ii_a + GzA_ * (vli - eppi_a) - BzA_ * (vlr - eppr_a);
      f[IR_B]    = -ir_b + GzB_ * (vlr - eppr_b) + BzB_ * (vli - eppi_b);
      f[II_B]    = -ii_b + GzB_ * (vli - eppi_b) - BzB_ * (vlr - eppr_b);
      f[IR_C]    = -ir_c + GzC_ * (vlr - eppr_c) + BzC_ * (vli - eppi_c);
      f[II_C]    = -ii_c + GzC_ * (vli - eppi_c) - BzC_ * (vlr - eppr_c);
      f[GM_D]    = -gm_d + MD_ * (pr_d / (vf_d * vf_d) + sst_d * (GstD_ - pr_d / (vf_d * vf_d)));
      f[BM_D]    = -bm_d + MD_ * (qr_d / (vf_d * vf_d) + sst_d * (BstD_ - qr_d / (vf_d * vf_d)));
      f[IR_D]    = -ir_d + kon_d * (gm_d * vlr + bm_d * vli);
      f[II_D]    = -ii_d + kon_d * (gm_d * vli - bm_d * vlr);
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
    __attribute__((always_inline)) inline int Cmld<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(CmldInternalVariables::IR);
      const auto II = static_cast<size_t>(CmldInternalVariables::II);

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
    void Cmld<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cmld");
      const Model::ParameterReader    reader(data, "Cmld");

      ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_a_ = initial_values.readReal(InitialValue::speed_a).value_or(speed_a_);
      speed_b_ = initial_values.readReal(InitialValue::speed_b).value_or(speed_b_);
      speed_c_ = initial_values.readReal(InitialValue::speed_c).value_or(speed_c_);
      bf_      = initial_values.readReal(InitialValue::bf).value_or(bf_);
      freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);

      Mbase_  = reader.readReal(Params::Mbase).value_or(Mbase_);
      Bss_    = reader.readReal(Params::Bss).value_or(Bss_);
      Rfdr_   = reader.readNonNegative(Params::Rfdr).value_or(Rfdr_);
      Xfdr_   = reader.readNonNegative(Params::Xfdr).value_or(Xfdr_);
      Fb_     = reader.readNonNegative(Params::Fb).value_or(Fb_);
      Xxf_    = reader.readNonNegative(Params::Xxf).value_or(Xxf_);
      Tfixhs_ = reader.readReal(Params::Tfixhs).value_or(Tfixhs_);
      Tfixls_ = reader.readReal(Params::Tfixls).value_or(Tfixls_);
      LTC_    = reader.readInteger(Params::LTC).value_or(LTC_);
      Tmin_   = reader.readReal(Params::Tmin).value_or(Tmin_);
      Tmax_   = reader.readReal(Params::Tmax).value_or(Tmax_);
      Step_   = reader.readReal(Params::Step).value_or(Step_);
      Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
      Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
      FmA_    = reader.readNonNegative(Params::FmA).value_or(FmA_);
      FmB_    = reader.readNonNegative(Params::FmB).value_or(FmB_);
      FmC_    = reader.readNonNegative(Params::FmC).value_or(FmC_);
      FmD_    = reader.readNonNegative(Params::FmD).value_or(FmD_);
      Fel_    = reader.readNonNegative(Params::Fel).value_or(Fel_);
      PFel_   = reader.readReal(Params::PFel).value_or(PFel_);
      Vd1_    = reader.readReal(Params::Vd1).value_or(Vd1_);
      Vd2_    = reader.readReal(Params::Vd2).value_or(Vd2_);
      PFs_    = reader.readReal(Params::PFs).value_or(PFs_);
      P1e_    = reader.readNonNegative(Params::P1e).value_or(P1e_);
      P1c_    = reader.readReal(Params::P1c).value_or(P1c_);
      P2e_    = reader.readNonNegative(Params::P2e).value_or(P2e_);
      P2c_    = reader.readReal(Params::P2c).value_or(P2c_);
      Pfrq_   = reader.readReal(Params::Pfrq).value_or(Pfrq_);
      Q1e_    = reader.readNonNegative(Params::Q1e).value_or(Q1e_);
      Q1c_    = reader.readReal(Params::Q1c).value_or(Q1c_);
      Q2e_    = reader.readNonNegative(Params::Q2e).value_or(Q2e_);
      Q2c_    = reader.readReal(Params::Q2c).value_or(Q2c_);
      Qfrq_   = reader.readReal(Params::Qfrq).value_or(Qfrq_);
      MtypA_  = reader.readInteger(Params::MtypA).value_or(MtypA_);
      LFmA_   = reader.readReal(Params::LFmA).value_or(LFmA_);
      RaA_    = reader.readNonNegative(Params::RaA).value_or(RaA_);
      LsA_    = reader.readReal(Params::LsA).value_or(LsA_);
      LpA_    = reader.readReal(Params::LpA).value_or(LpA_);
      LppA_   = reader.readReal(Params::LppA).value_or(LppA_);
      TpoA_   = reader.readReal(Params::TpoA).value_or(TpoA_);
      TppoA_  = reader.readNonNegative(Params::TppoA).value_or(TppoA_);
      HA_     = reader.readReal(Params::HA).value_or(HA_);
      etrqA_  = reader.readNonNegative(Params::etrqA).value_or(etrqA_);
      Ftr1A_  = reader.readReal(Params::Ftr1A).value_or(Ftr1A_);
      Ftrt2A_ = reader.readReal(Params::Ftrt2A).value_or(Ftrt2A_);
      MtypB_  = reader.readInteger(Params::MtypB).value_or(MtypB_);
      LFmB_   = reader.readReal(Params::LFmB).value_or(LFmB_);
      RaB_    = reader.readNonNegative(Params::RaB).value_or(RaB_);
      LsB_    = reader.readReal(Params::LsB).value_or(LsB_);
      LpB_    = reader.readReal(Params::LpB).value_or(LpB_);
      LppB_   = reader.readReal(Params::LppB).value_or(LppB_);
      TpoB_   = reader.readReal(Params::TpoB).value_or(TpoB_);
      TppoB_  = reader.readNonNegative(Params::TppoB).value_or(TppoB_);
      HB_     = reader.readReal(Params::HB).value_or(HB_);
      etrqB_  = reader.readNonNegative(Params::etrqB).value_or(etrqB_);
      Ftr1B_  = reader.readReal(Params::Ftr1B).value_or(Ftr1B_);
      Ftrt2B_ = reader.readReal(Params::Ftrt2B).value_or(Ftrt2B_);
      MtypC_  = reader.readInteger(Params::MtypC).value_or(MtypC_);
      LFmC_   = reader.readReal(Params::LFmC).value_or(LFmC_);
      RaC_    = reader.readNonNegative(Params::RaC).value_or(RaC_);
      LsC_    = reader.readReal(Params::LsC).value_or(LsC_);
      LpC_    = reader.readReal(Params::LpC).value_or(LpC_);
      LppC_   = reader.readReal(Params::LppC).value_or(LppC_);
      TpoC_   = reader.readReal(Params::TpoC).value_or(TpoC_);
      TppoC_  = reader.readNonNegative(Params::TppoC).value_or(TppoC_);
      HC_     = reader.readReal(Params::HC).value_or(HC_);
      etrqC_  = reader.readNonNegative(Params::etrqC).value_or(etrqC_);
      Ftr1C_  = reader.readReal(Params::Ftr1C).value_or(Ftr1C_);
      Ftrt2C_ = reader.readReal(Params::Ftrt2C).value_or(Ftrt2C_);
      Tstall_ = reader.readReal(Params::Tstall).value_or(Tstall_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
      CompLF_ = reader.readReal(Params::CompLF).value_or(CompLF_);
      CompPF_ = reader.readReal(Params::CompPF).value_or(CompPF_);
      Rstall_ = reader.readNonNegative(Params::Rstall).value_or(Rstall_);
      Xstall_ = reader.readReal(Params::Xstall).value_or(Xstall_);
      LFadj_  = reader.readReal(Params::LFadj).value_or(LFadj_);
      Kp1_    = reader.readReal(Params::Kp1).value_or(Kp1_);
      Np1_    = reader.readReal(Params::Np1).value_or(Np1_);
      Kq1_    = reader.readReal(Params::Kq1).value_or(Kq1_);
      Nq1_    = reader.readReal(Params::Nq1).value_or(Nq1_);
      Kp2_    = reader.readNonNegative(Params::Kp2).value_or(Kp2_);
      Np2_    = reader.readReal(Params::Np2).value_or(Np2_);
      Kq2_    = reader.readReal(Params::Kq2).value_or(Kq2_);
      Nq2_    = reader.readReal(Params::Nq2).value_or(Nq2_);
      Vbrk_   = reader.readReal(Params::Vbrk).value_or(Vbrk_);
      CmpKpf_ = reader.readReal(Params::CmpKpf).value_or(CmpKpf_);
      CmpKqf_ = reader.readReal(Params::CmpKqf).value_or(CmpKqf_);
      Vc1off_ = reader.readReal(Params::Vc1off).value_or(Vc1off_);
      Vc2off_ = reader.readNonNegative(Params::Vc2off).value_or(Vc2off_);
      Vc1on_  = reader.readReal(Params::Vc1on).value_or(Vc1on_);
      Vc2on_  = reader.readNonNegative(Params::Vc2on).value_or(Vc2on_);
      Tth_    = reader.readReal(Params::Tth).value_or(Tth_);
      Th1t_   = reader.readReal(Params::Th1t).value_or(Th1t_);
      Th2t_   = reader.readReal(Params::Th2t).value_or(Th2t_);
      Fuvr_   = reader.readReal(Params::Fuvr).value_or(Fuvr_);
      Frcel_  = reader.readReal(Params::Frcel).value_or(Frcel_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cmld<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(CmldInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(CmldInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(CmldInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(CmldInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(CmldInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(CmldInternalVariables::II)]; });
      monitor_->set(Variable::vload, [this]
                    { return std::sqrt(y_.getData()[static_cast<size_t>(CmldInternalVariables::VLR)] * y_.getData()[static_cast<size_t>(CmldInternalVariables::VLR)] + y_.getData()[static_cast<size_t>(CmldInternalVariables::VLI)] * y_.getData()[static_cast<size_t>(CmldInternalVariables::VLI)]); });
      monitor_->set(Variable::omega_a, [this]
                    { return y_.getData()[static_cast<size_t>(CmldInternalVariables::OMEGA_A)]; });
      monitor_->set(Variable::omega_b, [this]
                    { return y_.getData()[static_cast<size_t>(CmldInternalVariables::OMEGA_B)]; });
      monitor_->set(Variable::omega_c, [this]
                    { return y_.getData()[static_cast<size_t>(CmldInternalVariables::OMEGA_C)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Cmld<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Cmld: Tv and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cmld<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tv_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tv_ = std::max(Tv_, TIME_CONSTANT_MINIMUM);
      Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

      MA_  = static_cast<RealT>(FmA_ > ZERO<RealT>);
      XsA_ = LpA_;
      TkA_ = static_cast<RealT>(1.0e-3);
      if (TppoA_ > ZERO<RealT>)
      {
        XsA_ = LppA_;
        TkA_ = TppoA_;
      }
      dXsA_ = MA_ * (LsA_ - LpA_);
      dXpA_ = MA_ * (LpA_ - XsA_);
      GzA_  = MA_ * RaA_ / (RaA_ * RaA_ + XsA_ * XsA_);
      BzA_  = MA_ * XsA_ / (RaA_ * RaA_ + XsA_ * XsA_);
      MB_   = static_cast<RealT>(FmB_ > ZERO<RealT>);
      XsB_  = LpB_;
      TkB_  = static_cast<RealT>(1.0e-3);
      if (TppoB_ > ZERO<RealT>)
      {
        XsB_ = LppB_;
        TkB_ = TppoB_;
      }
      dXsB_ = MB_ * (LsB_ - LpB_);
      dXpB_ = MB_ * (LpB_ - XsB_);
      GzB_  = MB_ * RaB_ / (RaB_ * RaB_ + XsB_ * XsB_);
      BzB_  = MB_ * XsB_ / (RaB_ * RaB_ + XsB_ * XsB_);
      MC_   = static_cast<RealT>(FmC_ > ZERO<RealT>);
      XsC_  = LpC_;
      TkC_  = static_cast<RealT>(1.0e-3);
      if (TppoC_ > ZERO<RealT>)
      {
        XsC_ = LppC_;
        TkC_ = TppoC_;
      }
      dXsC_ = MC_ * (LsC_ - LpC_);
      dXpC_ = MC_ * (LpC_ - XsC_);
      GzC_  = MC_ * RaC_ / (RaC_ * RaC_ + XsC_ * XsC_);
      BzC_  = MC_ * XsC_ / (RaC_ * RaC_ + XsC_ * XsC_);
      MD_   = static_cast<RealT>(FmD_ > ZERO<RealT>);
      GstD_ = Rstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      BstD_ = Xstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      KqD_  = std::sqrt(ONE<RealT> - CompPF_ * CompPF_) / CompPF_;
      Vbk_  = Vbrk_ * (ONE<RealT> + LFadj_ * (CompLF_ - ONE<RealT>) );
      Fst_  = ONE<RealT> - FmA_ - FmB_ - FmC_ - FmD_ - Fel_;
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
    scalar_type& Cmld<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmld<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmld<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cmld<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
