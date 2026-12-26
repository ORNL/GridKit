#pragma once

/**
 * @file IeeestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEST Power System Stabilizer.
 */

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/Ieeest.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Ieeest<scalar_type, index_type>::Ieeest(const ModelDataT& data)
        : ComponentT(std::type_identity<Ieeest>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieeest<scalar_type, index_type>::~Ieeest()
      {
      }

      template <typename scalar_type, typename index_type>
      void Ieeest<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeest");

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Parameter::A1)]     = reader.readReal(Parameter::A1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::A2)]     = reader.readReal(Parameter::A2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::A3)]     = reader.readReal(Parameter::A3).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::A4)]     = reader.readReal(Parameter::A4).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::A5)]     = reader.readReal(Parameter::A5).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::A6)]     = reader.readReal(Parameter::A6).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::T1)]     = reader.readReal(Parameter::T1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::T2)]     = reader.readReal(Parameter::T2).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::T3)]     = reader.readReal(Parameter::T3).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::T4)]     = reader.readReal(Parameter::T4).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::T5)]     = reader.readReal(Parameter::T5).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::T6)]     = reader.readReal(Parameter::T6).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::Ks)]     = reader.readReal(Parameter::Ks).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::Lsmin)]  = reader.readReal(Parameter::Lsmin).value_or(-0.1);
        p[static_cast<size_t>(Parameter::Lsmax)]  = reader.readReal(Parameter::Lsmax).value_or(0.1);
        p[static_cast<size_t>(Parameter::Vcl)]    = reader.readReal(Parameter::Vcl).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::Vcu)]    = reader.readReal(Parameter::Vcu).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::Tdelay)] = reader.readReal(Parameter::Tdelay).value_or(ZERO<RealT>);

        setDerivedParameters(p);
      }

      /**
       * @brief Compute the notch coefficients and block masks
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Ieeest<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        ScalarT* d = p + Utilities::enum_size<IeeestParameters>();

        const ScalarT A1 = p[static_cast<size_t>(IeeestParameters::A1)];
        const ScalarT A2 = p[static_cast<size_t>(IeeestParameters::A2)];
        const ScalarT A3 = p[static_cast<size_t>(IeeestParameters::A3)];
        const ScalarT A4 = p[static_cast<size_t>(IeeestParameters::A4)];
        const ScalarT T2 = p[static_cast<size_t>(IeeestParameters::T2)];
        const ScalarT T4 = p[static_cast<size_t>(IeeestParameters::T4)];
        const ScalarT T6 = p[static_cast<size_t>(IeeestParameters::T6)];

        const ScalarT a2 = A2 + A4 + A1 * A3;
        const ScalarT a3 = A1 * A4 + A2 * A3;
        const ScalarT a4 = A2 * A4;

        d[static_cast<size_t>(IeeestDerivedParameters::a1)] = A1 + A3;
        d[static_cast<size_t>(IeeestDerivedParameters::a2)] = a2;
        d[static_cast<size_t>(IeeestDerivedParameters::a3)] = a3;
        d[static_cast<size_t>(IeeestDerivedParameters::a4)] = a4;

        // Precompute masks and safe inverse coefficients so the residual stays branch-free.
        const ScalarT use_notch     = static_cast<ScalarT>(a2 != ZERO<RealT> || a3 != ZERO<RealT> || a4 != ZERO<RealT>);
        const ScalarT use_4th_order = static_cast<ScalarT>(a4 != ZERO<RealT>);
        const ScalarT use_3rd_order = static_cast<ScalarT>(a4 == ZERO<RealT> && a3 != ZERO<RealT>);
        const ScalarT use_2nd_order = static_cast<ScalarT>(a4 == ZERO<RealT> && a3 == ZERO<RealT> && a2 != ZERO<RealT>);

        d[static_cast<size_t>(IeeestDerivedParameters::use_notch)]     = use_notch;
        d[static_cast<size_t>(IeeestDerivedParameters::bypass_notch)]  = ONE<RealT> - use_notch;
        d[static_cast<size_t>(IeeestDerivedParameters::use_4th_order)] = use_4th_order;
        d[static_cast<size_t>(IeeestDerivedParameters::use_3rd_order)] = use_3rd_order;
        d[static_cast<size_t>(IeeestDerivedParameters::use_2nd_order)] = use_2nd_order;
        d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a4)]   = use_4th_order / (a4 + (ONE<RealT> - use_4th_order));
        d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a3)]   = use_3rd_order / (a3 + (ONE<RealT> - use_3rd_order));
        d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a2)]   = use_2nd_order / (a2 + (ONE<RealT> - use_2nd_order));

        const ScalarT use_T2_block = static_cast<ScalarT>(T2 != ZERO<RealT>);
        const ScalarT use_T4_block = static_cast<ScalarT>(T4 != ZERO<RealT>);
        const ScalarT use_T6_block = static_cast<ScalarT>(T6 != ZERO<RealT>);

        d[static_cast<size_t>(IeeestDerivedParameters::use_T2_block)]    = use_T2_block;
        d[static_cast<size_t>(IeeestDerivedParameters::bypass_T2_block)] = ONE<RealT> - use_T2_block;
        d[static_cast<size_t>(IeeestDerivedParameters::use_T4_block)]    = use_T4_block;
        d[static_cast<size_t>(IeeestDerivedParameters::bypass_T4_block)] = ONE<RealT> - use_T4_block;
        d[static_cast<size_t>(IeeestDerivedParameters::use_T6_block)]    = use_T6_block;
        d[static_cast<size_t>(IeeestDerivedParameters::bypass_T6_block)] = ONE<RealT> - use_T6_block;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        ws_.resize(1);
        ws_.setToZero();
        ws_indices_.resize(1);
        ws_indices_[0] = INVALID_INDEX<IdxT>;

        if (auto output_port = ports_.out.template get<IeeestSignalOutputs::output>())
        {
          output_port.link(&y_.getData()[11], &(this->getVariableIndex(11)));
        }

        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeest<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();
        const ScalarT* d = p + Utilities::enum_size<IeeestParameters>();

        const RealT a1 = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::a1)]);
        const RealT a2 = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::a2)]);
        const RealT a3 = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::a3)]);
        const RealT a4 = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::a4)]);

        Model::ConfigurationChecks checks("Ieeest");

        auto input_port = ports_.in.template get<IeeestSignalInputs::input>();
        if (!input_port.connected())
        {
          checks.fail("required input signal U is not attached");
        }
        if (input_port.connected() && !input_port.linked())
        {
          checks.fail("input signal U attached with no linked source");
        }

        if (a4 == 0 && a3 == 0 && a2 == 0 && a1 != 0)
        {
          checks.fail("a2, a3, and a4 are all zero - no valid notch filter");
        }

        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::initialize()
      {
        const ScalarT* p = p_.getData();
        const ScalarT* d = p + Utilities::enum_size<IeeestParameters>();

        const RealT Ks    = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::Ks)]);
        const RealT Lsmin = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::Lsmin)]);
        const RealT Lsmax = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::Lsmax)]);

        const RealT use_notch       = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::use_notch)]);
        const RealT bypass_T6_block = static_cast<RealT>(d[static_cast<size_t>(IeeestDerivedParameters::bypass_T6_block)]);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeest: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto          input_port = ports_.in.template get<IeeestSignalInputs::input>();
        const ScalarT u          = input_port.readSignal();

        auto* y  = y_.getData();
        auto* yp = yp_.getData();

        for (IdxT i = 0; i < size_; ++i)
        {
          y[static_cast<size_t>(i)]  = 0.0;
          yp[static_cast<size_t>(i)] = 0.0;
        }

        ws_.getData()[0] = u;

        y[0] = use_notch * u;
        y[4] = u;
        y[5] = u;
        y[6] = u;
        y[7] = u;
        y[8] = u;
        y[9] = u;

        // Preserve the current T6 = 0 bypass behavior.
        y[10] = bypass_T6_block * Ks * u;
        y[11] = Math::clamp(y[10], Lsmin, Lsmax);

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        y_.setDataUpdated();
        yp_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::tagDifferentiable()
      {
        const ScalarT* p = p_.getData();

        const RealT T2 = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::T2)]);
        const RealT T4 = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::T4)]);
        const RealT T6 = static_cast<RealT>(p[static_cast<size_t>(IeeestParameters::T6)]);

        tag_[0]  = true;
        tag_[1]  = true;
        tag_[2]  = true;
        tag_[3]  = true;
        tag_[4]  = (T2 != 0.0);
        tag_[5]  = (T4 != 0.0);
        tag_[6]  = (T6 != 0.0);
        tag_[7]  = false;
        tag_[8]  = false;
        tag_[9]  = false;
        tag_[10] = false;
        tag_[11] = false;

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeest<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          const ScalarT*                  p,
          ScalarT*                        f) const
      {
        const ScalarT* d = p + Utilities::enum_size<IeeestParameters>();

        const ScalarT A5    = p[static_cast<size_t>(IeeestParameters::A5)];
        const ScalarT A6    = p[static_cast<size_t>(IeeestParameters::A6)];
        const ScalarT T1    = p[static_cast<size_t>(IeeestParameters::T1)];
        const ScalarT T2    = p[static_cast<size_t>(IeeestParameters::T2)];
        const ScalarT T3    = p[static_cast<size_t>(IeeestParameters::T3)];
        const ScalarT T4    = p[static_cast<size_t>(IeeestParameters::T4)];
        const ScalarT T5    = p[static_cast<size_t>(IeeestParameters::T5)];
        const ScalarT T6    = p[static_cast<size_t>(IeeestParameters::T6)];
        const ScalarT Ks    = p[static_cast<size_t>(IeeestParameters::Ks)];
        const ScalarT Lsmin = p[static_cast<size_t>(IeeestParameters::Lsmin)];
        const ScalarT Lsmax = p[static_cast<size_t>(IeeestParameters::Lsmax)];

        const ScalarT a1              = d[static_cast<size_t>(IeeestDerivedParameters::a1)];
        const ScalarT a2              = d[static_cast<size_t>(IeeestDerivedParameters::a2)];
        const ScalarT a3              = d[static_cast<size_t>(IeeestDerivedParameters::a3)];
        const ScalarT use_notch       = d[static_cast<size_t>(IeeestDerivedParameters::use_notch)];
        const ScalarT bypass_notch    = d[static_cast<size_t>(IeeestDerivedParameters::bypass_notch)];
        const ScalarT use_4th_order   = d[static_cast<size_t>(IeeestDerivedParameters::use_4th_order)];
        const ScalarT use_3rd_order   = d[static_cast<size_t>(IeeestDerivedParameters::use_3rd_order)];
        const ScalarT use_2nd_order   = d[static_cast<size_t>(IeeestDerivedParameters::use_2nd_order)];
        const ScalarT safe_inv_a4     = d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a4)];
        const ScalarT safe_inv_a3     = d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a3)];
        const ScalarT safe_inv_a2     = d[static_cast<size_t>(IeeestDerivedParameters::safe_inv_a2)];
        const ScalarT use_T2_block    = d[static_cast<size_t>(IeeestDerivedParameters::use_T2_block)];
        const ScalarT bypass_T2_block = d[static_cast<size_t>(IeeestDerivedParameters::bypass_T2_block)];
        const ScalarT use_T4_block    = d[static_cast<size_t>(IeeestDerivedParameters::use_T4_block)];
        const ScalarT bypass_T4_block = d[static_cast<size_t>(IeeestDerivedParameters::bypass_T4_block)];
        const ScalarT use_T6_block    = d[static_cast<size_t>(IeeestDerivedParameters::use_T6_block)];
        const ScalarT bypass_T6_block = d[static_cast<size_t>(IeeestDerivedParameters::bypass_T6_block)];

        ScalarT x1  = y[0];
        ScalarT x2  = y[1];
        ScalarT x3  = y[2];
        ScalarT x4  = y[3];
        ScalarT x5  = y[4];
        ScalarT x6  = y[5];
        ScalarT x7  = y[6];
        ScalarT v4  = y[7];
        ScalarT v5  = y[8];
        ScalarT v6  = y[9];
        ScalarT v7  = y[10];
        ScalarT vss = y[11];

        ScalarT x1_dot = yp[0];
        ScalarT x2_dot = yp[1];
        ScalarT x3_dot = yp[2];
        ScalarT x4_dot = yp[3];
        ScalarT x5_dot = yp[4];
        ScalarT x6_dot = yp[5];
        ScalarT x7_dot = yp[6];

        ScalarT u = ws[0];

        const ScalarT x2_rhs = (use_4th_order + use_3rd_order) * x3
                               + use_2nd_order * (-x1 - a1 * x2 + u) * safe_inv_a2;

        const ScalarT t2 = T2 + bypass_T2_block;
        const ScalarT t4 = T4 + bypass_T4_block;

        f[0] = -x1_dot + use_notch * x2;
        f[1] = -x2_dot + x2_rhs;
        f[2] = -x3_dot + use_4th_order * x4
               + use_3rd_order * (-x1 - a1 * x2 - a2 * x3 + u) * safe_inv_a3;
        f[3]  = -x4_dot + use_4th_order * (-x1 - a1 * x2 - a2 * x3 - a3 * x4 + u) * safe_inv_a4;
        f[4]  = -use_T2_block * x5_dot + (v4 - x5) / t2;
        f[5]  = -use_T4_block * x6_dot + (v5 - x6) / t4;
        f[6]  = -T6 * x7_dot - x7 + v6;
        f[7]  = -v4 + bypass_notch * u + use_notch * (x1 + A5 * x2 + A6 * x2_rhs);
        f[8]  = -v5 + use_T2_block * Math::leadlag(v4, x5, T1, t2) + bypass_T2_block * v4;
        f[9]  = -v6 + use_T4_block * Math::leadlag(v5, x6, T3, t4) + bypass_T4_block * v5;
        f[10] = use_T6_block * (-T6 * v7 + Ks * T5 * (v6 - x7)) + bypass_T6_block * (Ks * v6 - v7);
        f[11] = -vss + Math::clamp(v7, Lsmin, Lsmax);

        return 0;
      }

      /**
       * @brief Set the system variable index of the connected input signal
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setSignalIndices()
      {
        ws_indices_[0] = INVALID_INDEX<IdxT>;
        if (auto input_port = ports_.in.template get<IeeestSignalInputs::input>())
        {
          ws_indices_[0] = input_port.signalVariableIndex();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateResidual()
      {
        auto* ws = ws_.getData();

        if (auto input_port = ports_.in.template get<IeeestSignalInputs::input>())
        {
          ws[0] = input_port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, nullptr, ws, p_.getData(), f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeest<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Ieeest<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[11]; });
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
