/**
 * @file LoadRLC.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT parallel RLC load.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLCData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase load with a resistor, an inductor and a capacitor in parallel
    template <typename scalar_type, typename index_type>
    class LoadRLC final : public Device<scalar_type, index_type, LoadRLC, LoadRLCData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, LoadRLC, LoadRLCData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = LoadRLCData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = LOADRLC_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<LoadRLC, LoadRLCData>;

    public:
      explicit LoadRLC(const ModelDataT& data);
      ~LoadRLC() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename T>
      int evaluateInternalResidual(const T* y, const T* yp, const T* w, T* f) const;

      template <typename T>
      int evaluateCouplingResidual(const T* y, const T* yp, const T* w, T* h) const;

    private:
      template <typename T>
      T current(IdxT phase, const T* y, T voltage, T derivative) const;

      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      IdxT               num_phases_{0}; ///< Number of phases
      std::vector<RealT> R_;             ///< Resistance of each phase [ohm]
      std::vector<RealT> L_;             ///< Inductance of each phase [H]
      std::vector<RealT> C_;             ///< Capacitance of each phase [F]

      InitialValue<RealT> i_;

      IdxT i_l_offset_{0}; ///< First entry of `I_L` in `y` and `f`
      IdxT v_offset_{0};   ///< First entry of `V` in `w`
      IdxT dv_offset_{0};  ///< First entry of `DV` in `w`
      IdxT i_offset_{0};   ///< First entry of `I` in `h`

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
