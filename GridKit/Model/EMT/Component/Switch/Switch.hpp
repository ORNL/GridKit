/**
 * @file Switch.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT ideal switch.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Switch/SwitchData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase ideal switch
    template <typename scalar_type, typename index_type>
    class Switch final : public Device<scalar_type, index_type, Switch, SwitchData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, Switch, SwitchData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = SwitchData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = SWITCH_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Switch, SwitchData>;

    public:
      explicit Switch(const ModelDataT& data);
      ~Switch() override;

      Model::ConfigurationChecks verify() const override;

      void setInitialValues(const DeviceState<RealT>& state) override;
      int  initialize() override;
      int  setAbsoluteTolerance(RealT rel_tol) override;
      int  evaluateJacobian() override;

      template <typename T>
      int evaluateInternalResidual(const T* y, const T* yp, const T* w, T* f) const;

      template <typename T>
      int evaluateCouplingResidual(const T* y, const T* yp, const T* w, T* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      IdxT num_phases_{0}; ///< Number of phases

      InitialValue<RealT> i12_;
      InitialValue<RealT> open_;

      IdxT i12_offset_{0};  ///< First entry of `I12` in `y` and `f`
      IdxT v1_offset_{0};   ///< First entry of `V1` in `w`
      IdxT v2_offset_{0};   ///< First entry of `V2` in `w`
      IdxT open_offset_{0}; ///< First entry of `OPEN` in `w`
      IdxT i1_offset_{0};   ///< First entry of `I1` in `h`
      IdxT i2_offset_{0};   ///< First entry of `I2` in `h`

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
