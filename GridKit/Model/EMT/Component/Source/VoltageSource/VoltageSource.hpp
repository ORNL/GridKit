/**
 * @file VoltageSource.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT voltage source.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase sinusoidal voltage source behind an admittance
    template <typename scalar_type, typename index_type>
    class VoltageSource final : public Device<scalar_type, index_type, VoltageSource, VoltageSourceData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, VoltageSource, VoltageSourceData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = VoltageSourceData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = VOLTAGESOURCE_MANIFEST;

    private:
      using VectorFitT = VectorFit<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<VoltageSource, VoltageSourceData>;

    public:
      explicit VoltageSource(const ModelDataT& data);
      ~VoltageSource() override;

      Model::ConfigurationChecks verify() const override;

      void setInitialValues(const DeviceState<RealT>& state) override;
      int  initialize() override;
      int  setAbsoluteTolerance(RealT rel_tol) override;
      int  evaluateJacobian() override;

      template <typename value_type>
      int evaluateInternalResidual(const value_type* y,
                                   const value_type* yp,
                                   const value_type* w,
                                   value_type*       f) const;

      template <typename value_type>
      int evaluateCouplingResidual(const value_type* y,
                                   const value_type* yp,
                                   const value_type* w,
                                   value_type*       h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      VectorFitT         admittance_; ///< Terminal admittance
      IdxT               num_phases_{0};
      std::vector<RealT> E_;          ///< RMS source voltages [V]
      std::vector<RealT> phi_;        ///< Source phase offsets [rad]
      RealT              omega_{0.0}; ///< Source angular frequency [rad/s]

      InitialValue<RealT> i_;

      // The voltages across the admittance occupy the first N entries of y and f.
      IdxT i_offset_{0}; ///< First current injection
      IdxT y_offset_{0}; ///< First admittance memory state

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
