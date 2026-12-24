/**
 * @file Wt3g2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3G2 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT3G2 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3g2<scalar_type, index_type>::Wt3g2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt3g2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3g2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3g2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt3g2<scalar_type, index_type>::~Wt3g2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT3G2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3g2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3g2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xeq_ > ZERO<RealT>, "Xeq must be positive");
        checks.check(Pllmax_ > ZERO<RealT>, "Pllmax must be positive");
        checks.check(VLVPL1_ < VLVPL2_, "VLVPL1 must be less than VLVPL2");
        checks.check(VHVRCR_ > VA1_, "VHVRCR must exceed the low-voltage current logic breakpoint");
        checks.check(RIP_LVPL_ > ZERO<RealT>, "RIP_LVPL must be positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt3g2: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT ec = std::sqrt(vr * vr + vi * vi);
        const ScalarT pbr{pbranch_};
        const ScalarT eqcmd{eqcmd_};

        ScalarT iqx{ZERO<RealT>};
        if (ec > VHVRCR_)
        {
          iqx = CurHVRCR_;
        }

        y[EQ]    = eqcmd;
        y[IP]    = this->toComponentBase(pbr / ec) / Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        y[VM]    = ec;
        y[XPLL]  = ZERO<RealT>;
        y[DELTA] = std::atan2(vi, vr);
        y[IQX]   = iqx;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[EQCMD] = ScalarT{eqcmd_};
        w[IPCMD] = ScalarT{ipcmd_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Wt3g2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EQ]    = in_service_;
        tag_[IP]    = in_service_;
        tag_[VM]    = in_service_;
        tag_[XPLL]  = in_service_;
        tag_[DELTA] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3g2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3g2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT eq    = y[EQ];
        const ScalarT ip    = y[IP];
        const ScalarT vm    = y[VM];
        const ScalarT xpll  = y[XPLL];
        const ScalarT delta = y[DELTA];
        const ScalarT iqx   = y[IQX];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT eq_dot    = yp[EQ];
        const ScalarT ip_dot    = yp[IP];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT xpll_dot  = yp[XPLL];
        const ScalarT delta_dot = yp[DELTA];

        const ScalarT eqcmd = w[EQCMD];
        const ScalarT ipcmd = this->toComponentBase(w[IPCMD]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT wbase   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT cosd    = std::cos(delta);
        const ScalarT sind    = std::sin(delta);
        const ScalarT vy      = vi * cosd - vr * sind;
        const ScalarT epll    = Kpll_ / wbase * vy;
        const ScalarT il      = Math::linseg(vm, VLVPL1_, VLVPL2_, GLVPL_) + KL_ * Math::ramp(vm - VLVPL2_);
        const ScalarT ip_rate = rrpwr<ScalarT>(ip, (ipcmd - ip) / Tipcmd_, RIP_LVPL_);
        const ScalarT ix      = ip * Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        const ScalarT iy      = iqx - eq / Xeq_;
        const ScalarT vn      = pll_on_ + (ONE<RealT> - pll_on_) * ec;
        const ScalarT ux      = pll_on_ * cosd + (ONE<RealT> - pll_on_) * vr;
        const ScalarT uy      = pll_on_ * sind + (ONE<RealT> - pll_on_) * vi;

        f[EQ]    = -eq_dot + (eqcmd - eq) / Tiqcmd_;
        f[IP]    = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM<RealT>) - ip_rate);
        f[VM]    = -vm_dot + (ec - vm) / T_LVPL_;
        f[XPLL]  = -xpll_dot + Math::antiwindup(xpll, Kipll_ * epll, -Pllmax_, Pllmax_);
        f[DELTA] = -delta_dot + wbase * Math::clamp(epll + xpll, -Pllmax_, Pllmax_);
        f[IQX]   = -iqx + Math::clamp(iqx + ec - VHVRCR_, ZERO<RealT>, CurHVRCR_);
        f[Y_IR]  = -this->toComponentBase(vn * ir) + ix * ux - iy * uy - vn * vi / Xeq_;
        f[Y_II]  = -this->toComponentBase(vn * ii) + ix * uy + iy * ux + vn * vr / Xeq_;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3g2<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3g2");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Wt3g2");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        eqcmd_   = initial_values.readReal(InitialValue::eqcmd).value_or(eqcmd_);
        ipcmd_   = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tiqcmd_   = reader.readNonNegative(Params::Tiqcmd).value_or(Tiqcmd_);
        Tipcmd_   = reader.readNonNegative(Params::Tipcmd).value_or(Tipcmd_);
        Kpll_     = reader.readNonNegative(Params::Kpll).value_or(Kpll_);
        Kipll_    = reader.readNonNegative(Params::Kipll).value_or(Kipll_);
        Pllmax_   = reader.readReal(Params::Pllmax).value_or(Pllmax_);
        VLVPL1_   = reader.readNonNegative(Params::VLVPL1).value_or(VLVPL1_);
        VLVPL2_   = reader.readReal(Params::VLVPL2).value_or(VLVPL2_);
        GLVPL_    = reader.readReal(Params::GLVPL).value_or(GLVPL_);
        VHVRCR_   = reader.readReal(Params::VHVRCR).value_or(VHVRCR_);
        CurHVRCR_ = reader.readNonNegative(Params::CurHVRCR).value_or(CurHVRCR_);
        RIP_LVPL_ = reader.readReal(Params::RIP_LVPL).value_or(RIP_LVPL_);
        T_LVPL_   = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);
        Xeq_      = reader.readReal(Params::Xeq).value_or(Xeq_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::eq, [this]
                      { return y_.getData()[EQ]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[DELTA]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT3G2_MANIFEST>({&Tiqcmd_, &Tipcmd_, &T_LVPL_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (GLVPL_ > ZERO<RealT>)
        {
          lvpl_on_ = ONE<RealT>;
        }
        if (Kpll_ > ZERO<RealT> || Kipll_ > ZERO<RealT>)
        {
          pll_on_ = ONE<RealT>;
        }
        KL_  = static_cast<RealT>(100.0);
        VA0_ = static_cast<RealT>(0.4);
        VA1_ = static_cast<RealT>(0.8);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
