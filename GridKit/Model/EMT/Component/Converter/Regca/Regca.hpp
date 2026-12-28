/**
 * @file Regca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT renewable energy generator/converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Converter/Regca/RegcaData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Regca`
    enum class RegcaInternalVariables : size_t
    {
      IL, ///< Recovering active-current ceiling [p.u.]
      IP, ///< Active current [p.u.]
      IQ, ///< Reactive current [p.u.]
      IA, ///< Current injection into the bus, phase a [A]
      IB, ///< Current injection into the bus, phase b [A]
      IC, ///< Current injection into the bus, phase c [A]
    };

    /// External variables of a `Regca`
    enum class RegcaExternalVariables : size_t
    {
      VT,    ///< Terminal voltage magnitude [p.u.]
      THETA, ///< Angle of the terminal voltage [rad]
      IPCMD, ///< Active-current order on the system base [p.u.]
      IQCMD, ///< Reactive-current order on the system base [p.u.]
    };

    /// Coupling terms of a `Regca`
    enum class RegcaCouplingTerms : size_t
    {
      IA, ///< Current injected into phase a of the bus [A]
      IB, ///< Current injected into phase b of the bus [A]
      IC, ///< Current injected into phase c of the bus [A]
    };

    /// Converter as a current source that follows limited current orders
    template <typename scalar_type, typename index_type>
    class Regca final : public Device<scalar_type, index_type, Regca, RegcaData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, Regca, RegcaData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = RegcaData<RealT, IdxT>;
      using InternalVariablesT = RegcaInternalVariables;
      using ExternalVariablesT = RegcaExternalVariables;
      using CouplingTermsT     = RegcaCouplingTerms;

      static constexpr const auto& MANIFEST = REGCA_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Regca, RegcaData>;

      static constexpr auto IL = static_cast<size_t>(RegcaInternalVariables::IL);
      static constexpr auto IP = static_cast<size_t>(RegcaInternalVariables::IP);
      static constexpr auto IQ = static_cast<size_t>(RegcaInternalVariables::IQ);
      static constexpr auto IA = static_cast<size_t>(RegcaInternalVariables::IA);
      static constexpr auto IB = static_cast<size_t>(RegcaInternalVariables::IB);
      static constexpr auto IC = static_cast<size_t>(RegcaInternalVariables::IC);

      static constexpr auto VT    = static_cast<size_t>(RegcaExternalVariables::VT);
      static constexpr auto THETA = static_cast<size_t>(RegcaExternalVariables::THETA);
      static constexpr auto IPCMD = static_cast<size_t>(RegcaExternalVariables::IPCMD);
      static constexpr auto IQCMD = static_cast<size_t>(RegcaExternalVariables::IQCMD);

      static constexpr auto H_IA = static_cast<size_t>(RegcaCouplingTerms::IA);
      static constexpr auto H_IB = static_cast<size_t>(RegcaCouplingTerms::IB);
      static constexpr auto H_IC = static_cast<size_t>(RegcaCouplingTerms::IC);

    public:
      explicit Regca(const ModelDataT& data);
      ~Regca() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void  initializeParameters(const ModelDataT& data);
      RealT peakCurrentBase() const;
      void  initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT mva_{0.0};    ///< Component power base [MVA]
      RealT Tg_{0.0};     ///< Time constant of the currents [s]
      RealT TM_{0.0};     ///< Time constant of the current ceiling [s]
      RealT Rqmax_{0.0};  ///< Upper rate limit of the reactive current, none when zero [p.u./s]
      RealT Rqmin_{0.0};  ///< Lower rate limit of the reactive current, none when zero [p.u./s]
      RealT Rpmax_{0.0};  ///< Maximum recovery rate of the ceiling [p.u./s]
      RealT IL1_{0.0};    ///< Full ceiling target [p.u.]
      RealT VL0_{0.0};    ///< Voltage at which the ceiling target is zero [p.u.]
      RealT VL1_{0.0};    ///< Voltage at which the ceiling target is full [p.u.]
      RealT VA0_{0.0};    ///< Voltage at which no current is available [p.u.]
      RealT VA1_{0.0};    ///< Voltage at which the whole ceiling is available [p.u.]
      RealT Vhvmax_{0.0}; ///< Voltage above which reactive current is absorbed [p.u.]
      RealT Khv_{0.0};    ///< Gain of the voltage response [p.u.]
      RealT Qmin_{0.0};   ///< Lower bound of the reduced order [p.u.]

      RealT               vt_{0.0};
      RealT               theta_{0.0};
      RealT               ipcmd_{0.0};
      RealT               iqcmd_{0.0};
      InitialValue<RealT> i_;

      RealT rq_max_on_{0.0}; ///< One with an upper rate limit of the reactive current
      RealT rq_min_on_{0.0}; ///< One with a lower rate limit of the reactive current

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
