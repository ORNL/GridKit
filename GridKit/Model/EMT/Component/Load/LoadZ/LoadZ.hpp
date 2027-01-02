/**
 * @file LoadZ.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT impedance load.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase impedance load
    template <typename scalar_type, typename index_type>
    class LoadZ final : public Device<scalar_type, index_type, LoadZ, LoadZData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, LoadZ, LoadZData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = LoadZData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = LOADZ_MANIFEST;

    private:
      using VectorFitT = VectorFit<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<LoadZ, LoadZData>;

    public:
      explicit LoadZ(const ModelDataT& data);
      ~LoadZ() override;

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

      VectorFitT z_;             ///< Impedance
      IdxT       num_phases_{0}; ///< Number of phases

      InitialValue<RealT> i_;
      InitialValue<RealT> q_;

      // The current injections occupy the first N entries of y and f.
      IdxT z_offset_{0}; ///< First impedance memory state

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
