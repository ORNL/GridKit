/**
 * @file PvArray.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT photovoltaic array.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/PvArray/PvArrayData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `PvArray`
    enum class PvArrayInternalVariables : size_t
    {
      I, ///< Current out of the positive terminal [A]
    };

    /// External variables of a `PvArray`
    enum class PvArrayExternalVariables : size_t
    {
      VPOS,       ///< Voltage of the positive terminal [V]
      VNEG,       ///< Voltage of the negative terminal [V]
      IRRADIANCE, ///< Irradiance over that of the curve
    };

    /// Coupling terms of a `PvArray`
    enum class PvArrayCouplingTerms : size_t
    {
      IPOS, ///< Current injected into the positive terminal [A]
      INEG, ///< Current injected into the negative terminal [A]
    };

    /// Photovoltaic array with a five-point current-voltage curve
    template <typename scalar_type, typename index_type>
    class PvArray final : public Device<scalar_type, index_type, PvArray, PvArrayData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, PvArray, PvArrayData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = PvArrayData<RealT, IdxT>;
      using InternalVariablesT = PvArrayInternalVariables;
      using ExternalVariablesT = PvArrayExternalVariables;
      using CouplingTermsT     = PvArrayCouplingTerms;

      static constexpr const auto& MANIFEST = PVARRAY_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<PvArray, PvArrayData>;

      static constexpr auto I = static_cast<size_t>(PvArrayInternalVariables::I);

      static constexpr auto VPOS       = static_cast<size_t>(PvArrayExternalVariables::VPOS);
      static constexpr auto VNEG       = static_cast<size_t>(PvArrayExternalVariables::VNEG);
      static constexpr auto IRRADIANCE = static_cast<size_t>(PvArrayExternalVariables::IRRADIANCE);

      static constexpr auto IPOS = static_cast<size_t>(PvArrayCouplingTerms::IPOS);
      static constexpr auto INEG = static_cast<size_t>(PvArrayCouplingTerms::INEG);

    public:
      explicit PvArray(const ModelDataT& data);
      ~PvArray() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      static constexpr size_t POINTS{5}; ///< Points of the curve

      std::vector<RealT> V_; ///< Voltage at each point of the curve, from zero to open circuit [V]
      std::vector<RealT> I_; ///< Current at each point of the curve, from short circuit to zero [A]

      RealT irradiance_{0.0};
      RealT i_{0.0};

      std::array<RealT, POINTS - 1> m_{}; ///< Slope of each segment of the curve [S]

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
