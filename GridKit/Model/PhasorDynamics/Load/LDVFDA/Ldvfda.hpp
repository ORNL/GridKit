/**
 * @file Ldvfda.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LDVFDA load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/LdvfdaData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Ldvfda`.
    enum class LdvfdaInternalVariables : size_t
    {
      XP,   ///< \f$x_P\f$ Active-power washout state
      XQ,   ///< \f$x_Q\f$ Reactive-power washout state
      MULT, ///< \f$m\f$ Cut-out multiplier
      G,    ///< \f$G\f$ Load conductance (component base)
      B,    ///< \f$B\f$ Load susceptance (component base)
      IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
      II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class LdvfdaExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class LdvfdaCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Variable-frequency drive load model with voltage washouts and low-voltage cut-out.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ldvfda : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename LdvfdaData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Ldvfda, LdvfdaData>;

      static constexpr auto XP   = static_cast<size_t>(LdvfdaInternalVariables::XP);
      static constexpr auto XQ   = static_cast<size_t>(LdvfdaInternalVariables::XQ);
      static constexpr auto MULT = static_cast<size_t>(LdvfdaInternalVariables::MULT);
      static constexpr auto G    = static_cast<size_t>(LdvfdaInternalVariables::G);
      static constexpr auto B    = static_cast<size_t>(LdvfdaInternalVariables::B);
      static constexpr auto Y_IR = static_cast<size_t>(LdvfdaInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(LdvfdaInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(LdvfdaExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(LdvfdaExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(LdvfdaCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(LdvfdaCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = LDVFDA_MANIFEST;

      explicit Ldvfda(const ModelDataT& data);
      ~Ldvfda() override;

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
      RealT K1_{static_cast<RealT>(0.05)};
      RealT T1_{static_cast<RealT>(0.1)};
      RealT K2_{static_cast<RealT>(0.05)};
      RealT T2_{static_cast<RealT>(0.1)};
      RealT Pmax_{static_cast<RealT>(1.2)};
      RealT Qmax_{static_cast<RealT>(1.2)};
      RealT V0_{static_cast<RealT>(0.5)};
      RealT V1_{static_cast<RealT>(0.7)};
      RealT Vrfrac_{ONE<RealT>};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT Pfinit_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Tg_{ZERO<RealT>};
      RealT Phi_{ZERO<RealT>};
      RealT Qhi_{ZERO<RealT>};
      RealT Pref_{ZERO<RealT>};
      RealT Qref_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
