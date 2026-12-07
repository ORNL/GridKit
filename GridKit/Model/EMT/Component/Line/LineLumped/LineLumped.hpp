/**
 * @file LineLumped.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT lumped line.
 */

#pragma once

#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumpedData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Submodels of a `LineLumped`, which has `y1` and `y2` when the case gives `Yp`
    enum class LineLumpedSubmodels : size_t
    {
      z,  ///< \f$\mathbf{z}\f$ Series impedance per unit length
      y1, ///< \f$\mathbf{y}_1\f$ Shunt admittance per unit length at terminal 1
      y2, ///< \f$\mathbf{y}_2\f$ Shunt admittance per unit length at terminal 2
    };

    /// N-phase, K-conductor lumped line, with conductor k on phase c_k
    template <typename scalar_type, typename index_type>
    class LineLumped final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using VectorFitT = VectorFit<scalar_type, index_type>;

    public:
      using ModelDataT         = LineLumpedData<RealT, IdxT>;
      using InternalVariablesT = LineLumpedInternalVariables;
      using BusesT             = LineLumpedBuses;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;
      using SubmodelsT         = LineLumpedSubmodels;

      static constexpr std::string_view CLASS_NAME = LINELUMPED_MANIFEST.class_name;

      explicit LineLumped(const ModelDataT& data);

      VectorFitT& submodel(SubmodelsT symbol);

      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      IdxT              num_phases_{0};     ///< N
      IdxT              num_conductors_{0}; ///< K
      IdxT              i12_offset_{0};     ///< First local index of `i12`
      IdxT              bus1_offset_{0};    ///< First external value of `bus1`
      IdxT              bus2_offset_{0};    ///< First external value of `bus2`
      std::vector<IdxT> c_;                 ///< Phase of each conductor, from 0
      RealT             dx_{ZERO<RealT>};   ///< Segment length [m]
      bool              shunt_{false};      ///< Whether the case gives a shunt admittance
    };
  } // namespace EMT
} // namespace GridKit
