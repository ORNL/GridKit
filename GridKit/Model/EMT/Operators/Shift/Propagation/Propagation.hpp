/**
 * @file Propagation.hpp
 * @brief EMT current propagation operator.
 */

#pragma once

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/Signal.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Propagation/PropagationData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class PropagationInputs : size_t
    {
      u
    };

    /// Parallel delayed matrix responses summed into one signal.
    template <typename scalar_type, typename index_type>
    class Propagation final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using RealT      = typename ComponentT::RealT;
      using IdxT       = index_type;
      using SignalT    = Signal<scalar_type, index_type>;
      class Mode;

    public:
      using ModelDataT = PropagationData<RealT, IdxT>;
      using InputsT    = PropagationInputs;

      explicit Propagation(const ModelDataT& data);
      Model::ConfigurationChecks verify() const override;
      using ComponentT::initialize;
      int initialize(const InitialValue<RealT>& u, InitialValue<RealT>& y);
      int setAbsoluteTolerance(RealT rel_tol) override;

      SignalT& outputSignal() const
      {
        return *sum_;
      }

    private:
      IdxT               num_channels_;
      SignalT*           sum_;
      std::vector<Mode*> modes_;
    };
  } // namespace EMT
} // namespace GridKit
