/**
 * @file Signal.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT signal.
 */

#pragma once

#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/SignalData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// N signals, which are constant or follow the output added to their residuals
    template <typename scalar_type, typename index_type>
    class Signal final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = SignalData<RealT, IdxT>;
      using InternalVariablesT = SignalInternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = SIGNAL_MANIFEST.class_name;

      explicit Signal(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        allocate() override;
      int                        tagDifferentiable() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      /// Whether the signals are constant
      bool constant() const
      {
        return constant_;
      }

    private:
      IdxT num_signals_{0};  ///< N
      IdxT s_offset_{0};     ///< First local index of `s`
      bool constant_{false}; ///< Whether the signals are constant
    };
  } // namespace EMT
} // namespace GridKit
