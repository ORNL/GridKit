/**
 * @file Mppt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT maximum power point tracking.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Controller/Mppt/MpptData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `Mppt`
    enum class MpptInternalVariables : size_t
    {
      V,    ///< Measured voltage of the array [V]
      P,    ///< Measured power of the array on the system base [p.u.]
      VREF, ///< Voltage reference [V]
      X,    ///< Integral state [p.u.]
      PREF, ///< Power order on the system base [p.u.]
    };

    /// External variables of an `Mppt`
    enum class MpptExternalVariables : size_t
    {
      VPOS, ///< Voltage of the positive terminal of the array [V]
      VNEG, ///< Voltage of the negative terminal of the array [V]
      I,    ///< Current of the array [A]
    };

    /// Maximum power point tracking of a photovoltaic array
    template <typename scalar_type, typename index_type>
    class Mppt final : public Device<scalar_type, index_type, Mppt, MpptData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;

      using Device<scalar_type, index_type, Mppt, MpptData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = MpptData<RealT, IdxT>;
      using InternalVariablesT = MpptInternalVariables;
      using ExternalVariablesT = MpptExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = MPPT_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Mppt, MpptData>;

      static constexpr auto V    = static_cast<size_t>(MpptInternalVariables::V);
      static constexpr auto P    = static_cast<size_t>(MpptInternalVariables::P);
      static constexpr auto VREF = static_cast<size_t>(MpptInternalVariables::VREF);
      static constexpr auto X    = static_cast<size_t>(MpptInternalVariables::X);
      static constexpr auto PREF = static_cast<size_t>(MpptInternalVariables::PREF);

      static constexpr auto VPOS = static_cast<size_t>(MpptExternalVariables::VPOS);
      static constexpr auto VNEG = static_cast<size_t>(MpptExternalVariables::VNEG);
      static constexpr auto I    = static_cast<size_t>(MpptExternalVariables::I);

    public:
      explicit Mppt(const ModelDataT& data);
      ~Mppt() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT Tp_{0.0};   ///< Voltage and power measurement time constant [s]
      RealT Veps_{0.0}; ///< Voltage ripple below which the slope of the power is attenuated [V]
      RealT Km_{0.0};   ///< Tracking gain [V^2/s]
      RealT Kp_{0.0};   ///< Voltage proportional gain [p.u./V]
      RealT Ki_{0.0};   ///< Voltage integral gain [p.u./(V s)]

      RealT i_{0.0};
      RealT pref_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
