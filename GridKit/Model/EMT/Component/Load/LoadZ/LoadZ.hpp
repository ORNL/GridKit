/**
 * @file LoadZ.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT impedance load.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Submodels of a `LoadZ`
    enum class LoadZSubmodels : size_t
    {
      z, ///< Impedance operator
    };

    /// Polyphase impedance load
    template <typename scalar_type, typename index_type>
    class LoadZ final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using VectorFitT = VectorFit<scalar_type, index_type>;

    public:
      using ModelDataT         = LoadZData<RealT, IdxT>;
      using InternalVariablesT = LoadZInternalVariables;
      using BusesT             = LoadZBuses;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;
      using SubmodelsT         = LoadZSubmodels;

      static constexpr std::string_view CLASS_NAME = LOADZ_MANIFEST.class_name;

      explicit LoadZ(const ModelDataT& data);

      VectorFitT& submodel(SubmodelsT symbol);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int initializeSignals(std::span<InitialState> state) override;

      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> i_;

      IdxT num_phases_{0}; ///< Number of phases
      IdxT i_offset_{0};   ///< First local index of `i`
      IdxT bus_offset_{0}; ///< First external value of `bus`
    };
  } // namespace EMT
} // namespace GridKit
