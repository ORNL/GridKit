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
#include <numeric>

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
     * Operating-point feasibility is checked by initialize().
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
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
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

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Cmld: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<CmldSignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Cmld: initial values must be finite\n";
        return 1;
      }

      ret = vr * vr + vi * vi > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cmld: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cmld: initial active power must be drawn from the bus\n";
        return 1;
      }

      // Operating point of one motor on its own base
      struct Motor
      {
        char  name;              ///< Motor letter
        bool  three;             ///< Three-phase motor
        RealT share;             ///< Fraction of the load power
        RealT load;              ///< Loading factor
        RealT ra{ZERO<RealT>};   ///< Stator resistance
        RealT xs{ZERO<RealT>};   ///< Source reactance
        RealT dxs{ZERO<RealT>};  ///< Synchronous minus transient reactance
        RealT dxp{ZERO<RealT>};  ///< Transient minus source reactance
        RealT tpo{ZERO<RealT>};  ///< Transient time constant
        RealT tk{ZERO<RealT>};   ///< Sub-transient time constant
        RealT etrq{ZERO<RealT>}; ///< Torque exponent
        RealT pf{ONE<RealT>};    ///< Power factor
        RealT gst{ZERO<RealT>};  ///< Stall conductance
        RealT bst{ZERO<RealT>};  ///< Stall susceptance
        RealT rst{ZERO<RealT>};  ///< Stall resistance
        RealT vc1{ZERO<RealT>};  ///< Voltage at which contactors start to open
        RealT vc2{ZERO<RealT>};  ///< Voltage at which all contactors are open
        RealT th1{ZERO<RealT>};  ///< Temperature at which relays start to trip
        RealT th2{ZERO<RealT>};  ///< Temperature at which all relays have tripped
        RealT slip{ZERO<RealT>}; ///< Slip
        RealT epr{ZERO<RealT>};  ///< Transient voltage, real component
        RealT epi{ZERO<RealT>};  ///< Transient voltage, imaginary component
        RealT eppr{ZERO<RealT>}; ///< Sub-transient voltage, real component
        RealT eppi{ZERO<RealT>}; ///< Sub-transient voltage, imaginary component
        RealT ir{ZERO<RealT>};   ///< Current, real component
        RealT ii{ZERO<RealT>};   ///< Current, imaginary component
        RealT po{ZERO<RealT>};   ///< Running active power at breakdown
        RealT qo{ZERO<RealT>};   ///< Running reactive power at breakdown
        RealT vsb{HALF<RealT>};  ///< Voltage of transition to the stall curve
        RealT temp{ZERO<RealT>}; ///< Temperature
        RealT gm{ZERO<RealT>};   ///< Conductance before contactors and relays
        RealT bm{ZERO<RealT>};   ///< Susceptance before contactors and relays
        RealT q{ZERO<RealT>};    ///< Reactive power
      };

      Motor motors[] = {
          {.name = 'A', .three = true, .share = FmA_, .load = LFmA_, .ra = RaA_, .xs = XsA_, .dxs = dXsA_, .dxp = dXpA_, .tpo = TpoA_, .tk = TkA_, .etrq = etrqA_},
          {.name = 'B', .three = true, .share = FmB_, .load = LFmB_, .ra = RaB_, .xs = XsB_, .dxs = dXsB_, .dxp = dXpB_, .tpo = TpoB_, .tk = TkB_, .etrq = etrqB_},
          {.name = 'C', .three = true, .share = FmC_, .load = LFmC_, .ra = RaC_, .xs = XsC_, .dxs = dXsC_, .dxp = dXpC_, .tpo = TpoC_, .tk = TkC_, .etrq = etrqC_},
          {.name = 'D', .three = false, .share = FmD_, .load = CompLF_, .pf = CompPF_, .gst = GstD_, .bst = BstD_, .rst = Rstall_, .vc1 = Vc1off_, .vc2 = Vc2off_, .th1 = Th1t_, .th2 = Th2t_}};

      const RealT ff = freq - ONE<RealT>;
      const RealT w0 = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;

      // Solve a three-phase motor for the smallest slip that draws its load. Returns the reason of a failure
      auto induction = [&](Motor& m, RealT wr, RealT wi) -> std::string
      {
        auto power = [&](RealT slip) -> RealT
        {
          const RealT a  = w0 * m.tpo * slip;
          const RealT b  = w0 * m.tk * slip;
          const RealT ka = m.dxs / (ONE<RealT> + a * a);
          const RealT kb = m.dxp / (ONE<RealT> + b * b);
          const RealT zr = m.ra + ka * a + kb * b;
          const RealT zi = m.xs + ka + kb;
          const RealT z2 = zr * zr + zi * zi;

          m.ir   = (wr * zr + wi * zi) / z2;
          m.ii   = (wi * zr - wr * zi) / z2;
          m.epr  = ka * (a * m.ir - m.ii);
          m.epi  = ka * (a * m.ii + m.ir);
          m.eppr = m.epr + kb * (b * m.ir - m.ii);
          m.eppi = m.epi + kb * (b * m.ii + m.ir);
          return wr * m.ir + wi * m.ii;
        };

        // The power at a slip is proportional to the square of the voltage
        constexpr RealT step = static_cast<RealT>(1.0e-3);
        const RealT     v    = std::sqrt(wr * wr + wi * wi);
        RealT           upper{ZERO<RealT>};
        RealT           value = power(upper);
        if (value >= m.load)
        {
          return std::format("loading factor {:.4g} is below its losses; it needs a load-bus voltage below {:.4f}, not {:.4f}", m.load, v * std::sqrt(m.load / value), v);
        }
        RealT most{value};
        while (upper < ONE<RealT> && value < m.load)
        {
          upper += step;
          value  = power(upper);
          most   = std::max(most, value);
        }
        if (value < m.load)
        {
          return std::format("loading factor {:.4g} is above its pull-out power; it needs a load-bus voltage above {:.4f}, not {:.4f}", m.load, v * std::sqrt(m.load / most), v);
        }
        m.slip = bisect(upper - step, upper, [&](RealT slip)
                        { return power(slip) - m.load; });
        power(m.slip);
        m.q = wi * m.ir - wr * m.ii;
        return "";
      };

      // Scale the running curve of a single-phase motor to its load; the masks differ from one by rounding only
      auto compressor = [&](Motor& m, RealT wr, RealT wi) -> std::string
      {
        const RealT v2     = wr * wr + wi * wi;
        const RealT v      = std::sqrt(v2);
        const RealT lowest = std::max(Vbk_, m.vc1);
        if (v <= lowest)
        {
          return std::format("it needs a load-bus voltage above {:.4f}, not {:.4f}", lowest, v);
        }
        const RealT   kf    = ONE<RealT> + CmpKpf_ * ff;
        const RealT   kq    = ONE<RealT> + CmpKqf_ * ff;
        const RealT   up    = std::log(Math::ramp(v - Vbk_) + std::numeric_limits<RealT>::epsilon());
        const RealT   dn    = std::log(Math::ramp(Vbk_ - v) + std::numeric_limits<RealT>::epsilon());
        const RealT   shape = Kp1_ * std::exp(Np1_ * up) + Kp2_ * std::exp(Np2_ * dn);
        const RealT   kcon  = Math::linseg(v, m.vc2, m.vc1, ONE<RealT>);
        RealT         kth{ONE<RealT>};
        RealT         sst{ZERO<RealT>};
        RealT         kon{ZERO<RealT>};
        constexpr int iterations = 50;
        for (int k = 0; k < iterations; ++k)
        {
          const RealT last = kth - sst;
          const RealT pm   = m.load / (kcon * kth);
          m.po             = (pm - sst * m.gst * v2) / ((ONE<RealT> - sst) * kf) - shape;
          m.qo             = pm * std::sqrt(ONE<RealT> - m.pf * m.pf) / m.pf - Kq1_ * std::pow(ONE<RealT> - Vbk_, Nq1_);
          if (m.gst * Vbk_ * Vbk_ <= m.po)
          {
            return std::format("its stall curve gives {:.4g} at the breakdown voltage and must exceed the running power {:.4g}", m.gst * Vbk_ * Vbk_, m.po);
          }
          m.vsb          = stallBreak(m.po, Kp2_, Np2_, Vbk_, m.gst);
          sst            = Math::below(v, m.vsb);
          const RealT qm = (ONE<RealT> - sst) * (m.qo + Kq1_ * std::exp(Nq1_ * up) + Kq2_ * std::exp(Nq2_ * dn)) * kq + sst * m.bst * v2;
          m.gm           = pm / v2;
          m.bm           = qm / v2;
          m.temp         = m.rst * kcon * kcon * (pm * pm + qm * qm) / v2;
          kth            = ONE<RealT> - Math::linseg(m.temp, m.th1, m.th2, ONE<RealT>);
          kon            = kcon * kth;
          if (kth - sst == last)
          {
            break;
          }
        }
        m.ir = kon * (m.gm * wr + m.bm * wi);
        m.ii = kon * (m.gm * wi - m.bm * wr);
        m.q  = kon * m.bm * v2;
        if (m.temp >= m.th1)
        {
          return std::format("its temperature {:.4g} at a load-bus voltage of {:.4f} must be below its trip temperature {:.4g}", m.temp, v, m.th1);
        }
        return "";
      };

      // Reactive power of all components at a load-bus voltage and active power. A component without load has no conditions
      std::string failure;
      RealT       gsh{ONE<RealT>};
      RealT       bsh{ONE<RealT>};
      auto        demand = [&](RealT wr, RealT wi, RealT power) -> RealT
      {
        const RealT v    = std::sqrt(wr * wr + wi * wi);
        const RealT vs   = Math::max(v, Vlo_);
        const RealT logv = std::log(vs);
        gsh              = (P1c_ * std::exp(P1e_ * logv) + P2c_ * std::exp(P2e_ * logv) + P3_) / (vs * vs) * (ONE<RealT> + Pfrq_ * ff);
        bsh              = (Q1c_ * std::exp(Q1e_ * logv) + Q2c_ * std::exp(Q2e_ * logv) + Q3_) / (vs * vs) * (ONE<RealT> + Qfrq_ * ff);

        failure.clear();
        RealT q = power * Fel_ * kel_;
        if (Fel_ > ZERO<RealT> && v <= Vd1_)
        {
          failure = std::format("electronic load: it needs a load-bus voltage above Vd1 = {:.4f}, not {:.4f}", Vd1_, v);
        }
        if (Fst_ > ZERO<RealT>)
        {
          q += power * Fst_ * kst_ * bsh / gsh;
          if (gsh <= ZERO<RealT>)
          {
            failure = std::format("static load: its active-power factor at a load-bus voltage of {:.4f} must be positive", v);
          }
        }
        for (Motor& m : motors)
        {
          if (m.share <= ZERO<RealT>)
          {
            continue;
          }
          std::string reason;
          if (m.three)
          {
            reason = induction(m, wr, wi);
          }
          else
          {
            reason = compressor(m, wr, wi);
          }
          if (!reason.empty())
          {
            failure = std::format("motor {}: {}", m.name, reason);
          }
          q += m.share * power / m.load * m.q;
        }
        return q;
      };

      RealT mbase = Mbase_ * static_cast<RealT>(1.0e6);
      if (Mbase_ < ZERO<RealT>)
      {
        mbase = p * va_system_base_ / -Mbase_;
      }
      if (Mbase_ == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / static_cast<RealT>(0.8);
      }
      this->setComponentBase(mbase);

      // Transformer ratio with the low-side bus in the middle of Vmin and Vmax, in steps of the tap
      const RealT ihr = -this->toComponentBase(ir);
      const RealT ihi = -this->toComponentBase(ii);
      const RealT vhr = vr + Xt_ * ihi;
      const RealT vhi = vi - Xt_ * ihr;
      RealT       tap{ONE<RealT>};
      if (LTC_ == static_cast<IdxT>(-1))
      {
        tap = HALF<RealT> * (Vmin_ + Vmax_) * Tfixhs_ / std::sqrt(vhr * vhr + vhi * vhi) + ONE<RealT> - Tfixls_;
        tap = std::clamp(Tmin_ + Step_ * std::round((tap - Tmin_) / Step_), Tmin_, Tmax_);
      }
      kt_ = ONE<RealT>;
      if (Xxf_ > ZERO<RealT>)
      {
        kt_ = (tap + Tfixls_ - ONE<RealT>) / Tfixhs_;
      }
      const RealT isr = ihr / kt_;
      const RealT isi = ihi / kt_;
      const RealT vsr = kt_ * vhr;
      const RealT vsi = kt_ * vhi;

      // Feeder shunt compensation that balances the reactive power of the load bus
      constexpr RealT lowest = static_cast<RealT>(0.95);
      constexpr RealT rise   = static_cast<RealT>(0.1);
      const RealT     vlow   = std::sqrt(vsr * vsr + vsi * vsi);
      RealT           ifr{ZERO<RealT>};
      RealT           ifi{ZERO<RealT>};
      RealT           vlr{ZERO<RealT>};
      RealT           vli{ZERO<RealT>};
      RealT           load{ZERO<RealT>};
      RealT           bf{ZERO<RealT>};
      bool            balanced{false};
      constexpr int   iterations = 100;
      constexpr RealT tolerance  = static_cast<RealT>(1.0e-13);
      for (int k = 0; k < iterations && !balanced; ++k)
      {
        Bf1_ = Fb_ * bf;
        ifr  = isr + (Bss_ + Bf1_) * vsi;
        ifi  = isi - (Bss_ + Bf1_) * vsr;

        // Scale the feeder impedance: load bus not below 0.95 and not more than 0.1 above the low-side bus
        const RealT dvr   = Rfdr_ * ifr - Xfdr_ * ifi;
        const RealT dvi   = Rfdr_ * ifi + Xfdr_ * ifr;
        const RealT drop2 = dvr * dvr + dvi * dvi;
        const RealT along = vsr * dvr + vsi * dvi;
        const RealT full  = std::sqrt((vsr - dvr) * (vsr - dvr) + (vsi - dvi) * (vsi - dvi));
        RealT       scale{ONE<RealT>};
        if (full < lowest && vlow > lowest)
        {
          const RealT gap = vlow * vlow - lowest * lowest;
          scale           = gap / (along + std::sqrt(along * along - drop2 * gap));
        }
        if (full > vlow + rise)
        {
          const RealT gap = vlow * vlow - (vlow + rise) * (vlow + rise);
          scale           = (along + std::sqrt(along * along - drop2 * gap)) / drop2;
        }
        Rf_ = scale * Rfdr_;
        Xf_ = scale * Xfdr_;
        if (full < lowest && vlow <= lowest)
        {
          Rf_ = static_cast<RealT>(1.0e-7) * mbase / va_system_base_;
          Xf_ = static_cast<RealT>(1.0e-5) * mbase / va_system_base_;
        }

        vlr      = vsr - Rf_ * ifr + Xf_ * ifi;
        vli      = vsi - Rf_ * ifi - Xf_ * ifr;
        load     = vlr * ifr + vli * ifi;
        Bf2_     = (demand(vlr, vli, load) - vli * ifr + vlr * ifi) / (vlr * vlr + vli * vli);
        balanced = std::abs(Bf1_ + Bf2_ - bf) < tolerance;
        bf       = Bf1_ + Bf2_;
      }
      if (failure.empty() && !balanced)
      {
        failure = "the feeder compensation does not converge";
      }
      if (!failure.empty())
      {
        Log::error() << "Cmld: " << failure << "\n";
        return 1;
      }
      const RealT vl = std::sqrt(vlr * vlr + vli * vli);

      WA_                 = FmA_ * load / LFmA_;
      const RealT ir_a    = motors[0].ir;
      const RealT ii_a    = motors[0].ii;
      TloadA_             = (motors[0].eppr * motors[0].ir + motors[0].eppi * motors[0].ii) / std::pow(ONE<RealT> - motors[0].slip, motors[0].etrq);
      const RealT omega_a = -motors[0].slip;
      const RealT epr_a   = motors[0].epr;
      const RealT epi_a   = motors[0].epi;
      const RealT eppr_a  = motors[0].eppr;
      const RealT eppi_a  = motors[0].eppi;

      WB_                 = FmB_ * load / LFmB_;
      const RealT ir_b    = motors[1].ir;
      const RealT ii_b    = motors[1].ii;
      TloadB_             = (motors[1].eppr * motors[1].ir + motors[1].eppi * motors[1].ii) / std::pow(ONE<RealT> - motors[1].slip, motors[1].etrq);
      const RealT omega_b = -motors[1].slip;
      const RealT epr_b   = motors[1].epr;
      const RealT epi_b   = motors[1].epi;
      const RealT eppr_b  = motors[1].eppr;
      const RealT eppi_b  = motors[1].eppi;

      WC_                 = FmC_ * load / LFmC_;
      const RealT ir_c    = motors[2].ir;
      const RealT ii_c    = motors[2].ii;
      TloadC_             = (motors[2].eppr * motors[2].ir + motors[2].eppi * motors[2].ii) / std::pow(ONE<RealT> - motors[2].slip, motors[2].etrq);
      const RealT omega_c = -motors[2].slip;
      const RealT epr_c   = motors[2].epr;
      const RealT epi_c   = motors[2].epi;
      const RealT eppr_c  = motors[2].eppr;
      const RealT eppi_c  = motors[2].eppi;

      WD_                = FmD_ * load / CompLF_;
      const RealT ir_d   = motors[3].ir;
      const RealT ii_d   = motors[3].ii;
      PoD_               = motors[3].po;
      QoD_               = motors[3].qo;
      VsbD_              = motors[3].vsb;
      const RealT vf_d   = vl;
      const RealT temp_d = motors[3].temp;
      const RealT gm_d   = motors[3].gm;
      const RealT bm_d   = motors[3].bm;

      // Electronic and static loads
      const RealT vs  = Math::max(vl, Vlo_);
      const RealT gel = Fel_ * load / (vl * vl);
      const RealT gs  = Fst_ * load / (vl * vl);
      Pel0_           = ZERO<RealT>;
      Pst_            = ZERO<RealT>;
      if (Fel_ > ZERO<RealT>)
      {
        Pel0_ = gel * vs * vs / Math::linseg(vl, Vd2_, Vd1_, ONE<RealT>);
      }
      if (Fst_ > ZERO<RealT>)
      {
        Pst_ = gs / gsh;
      }
      Qst_           = kst_ * Pst_;
      const RealT bs = Qst_ * bsh;

      y[OMEGA_A] = omega_a;
      y[EPR_A]   = epr_a;
      y[EPI_A]   = epi_a;
      y[EPPR_A]  = eppr_a;
      y[EPPI_A]  = eppi_a;
      y[OMEGA_B] = omega_b;
      y[EPR_B]   = epr_b;
      y[EPI_B]   = epi_b;
      y[EPPR_B]  = eppr_b;
      y[EPPI_B]  = eppi_b;
      y[OMEGA_C] = omega_c;
      y[EPR_C]   = epr_c;
      y[EPI_C]   = epi_c;
      y[EPPR_C]  = eppr_c;
      y[EPPI_C]  = eppi_c;
      y[VF_D]    = vf_d;
      y[TEMP_D]  = temp_d;
      y[FF]      = ff;
      y[GEL]     = gel;
      y[GS]      = gs;
      y[BS]      = bs;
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
      y[IR_D]    = ir_d;
      y[II_D]    = ii_d;
      y[IR]      = ir;
      y[II]      = ii;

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
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(CmldExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<CmldSignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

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

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<CmldSignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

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
      const ScalarT sst_d  = Math::below(vf_d, VsbD_);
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
     * @brief Bisect a bracketed nondecreasing residual to machine rounding
     *
     * Used only by initialize().
     *
     * @param[in] a Lower endpoint.
     * @param[in] b Upper endpoint.
     * @param[in] residual Residual callable.
     * @return The endpoint with the smaller residual magnitude.
     */
    template <typename scalar_type, typename index_type>
    template <typename FuncT>
    typename Cmld<scalar_type, index_type>::RealT Cmld<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
    {
      while (true)
      {
        const RealT mid = std::midpoint(a, b);
        if (mid <= a || b <= mid)
        {
          break;
        }
        if (residual(mid) <= ZERO<RealT>)
        {
          a = mid;
        }
        else
        {
          b = mid;
        }
      }
      if (std::abs(residual(a)) <= std::abs(residual(b)))
      {
        return a;
      }
      return b;
    }

    /**
     * @brief Voltage where the running curve below breakdown meets the stall curve
     *
     * Used only by initialize().
     *
     * @param[in] po Running power at the breakdown voltage.
     * @param[in] kp2 Power coefficient below breakdown.
     * @param[in] np2 Power exponent below breakdown.
     * @param[in] vbrk Breakdown voltage.
     * @param[in] gstall Stall conductance.
     * @return Voltage of the intersection.
     */
    template <typename scalar_type, typename index_type>
    typename Cmld<scalar_type, index_type>::RealT Cmld<scalar_type, index_type>::stallBreak(RealT po, RealT kp2, RealT np2, RealT vbrk, RealT gstall)
    {
      return bisect(ZERO<RealT>, vbrk, [=](RealT v)
                    { return gstall * v * v - po - kp2 * std::pow(vbrk - v, np2); });
    }

    /**
     * @brief Read the parameters out of the model data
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

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
