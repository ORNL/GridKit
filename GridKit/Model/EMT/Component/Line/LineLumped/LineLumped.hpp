/**
 * @file LineLumped.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT lumped line.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <optional>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumpedData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase lumped line with one or more conductors per phase
    template <typename scalar_type, typename index_type>
    class LineLumped final : public Device<scalar_type, index_type, LineLumped, LineLumpedData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, LineLumped, LineLumpedData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = LineLumpedData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = LINELUMPED_MANIFEST;

    private:
      using VectorFitT = VectorFit<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<LineLumped, LineLumpedData>;

    public:
      explicit LineLumped(const ModelDataT& data);
      ~LineLumped() override;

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

      IdxT                      num_phases_{0};
      IdxT                      num_conductors_{0};
      std::vector<IdxT>         conductors_; ///< Local phase of each conductor, from 1
      RealT                     dx_{0.0};    ///< Segment length [m]
      VectorFitT                z_;          ///< Series impedance, scaled by -dx
      std::optional<VectorFitT> shunt_;      ///< Admittance at each terminal, scaled by -dx/2

      InitialValue<RealT> i12_;

      // The series currents occupy the first K entries of y and f.
      IdxT z_offset_{0};  ///< First series impedance memory state
      IdxT y1_offset_{0}; ///< First shunt memory state at terminal 1
      IdxT y2_offset_{0}; ///< First shunt memory state at terminal 2

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
