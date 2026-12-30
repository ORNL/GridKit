/**
 * @file Transformer.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT transformer.
 */

#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/BusPorts.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Transformer/TransformerCore.hpp>
#include <GridKit/Model/EMT/Component/Transformer/TransformerData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Bank of independent cores, each with two or three windings
    template <typename scalar_type, typename index_type>
    class Transformer final : public Device<scalar_type, index_type, Transformer, TransformerData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;

    public:
      using ScalarT                         = scalar_type;
      using IdxT                            = index_type;
      using RealT                           = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT                      = TransformerData<RealT, IdxT>;
      static constexpr const auto& MANIFEST = TRANSFORMER_MANIFEST;

    private:
      using ComponentT = Component<ScalarT, IdxT>;
      using MonitorT   = Model::VariableMonitor<Transformer, TransformerData>;

      using CoreT                      = TransformerCore<RealT>;
      using Complex                    = std::complex<RealT>;
      using Bus                        = typename ModelDataT::Buses;
      static constexpr size_t WINDINGS = 3;

      struct Ends
      {
        IdxT plus{INVALID_INDEX<IdxT>};
        IdxT minus{INVALID_INDEX<IdxT>};
      };

      struct InitialNode
      {
        Complex e, psi, iw;
      };

    public:
      explicit Transformer(const ModelDataT& data);
      ~Transformer() override;

      Model::ConfigurationChecks verify() const override;

      void appendSaturations(std::vector<Saturation<RealT, IdxT>>& terms) const;
      int  initialize() override;
      int  evaluateInternalResidual(const ScalarT* y, const ScalarT* yp, const ScalarT* w, ScalarT* f) const;
      int  evaluateCouplingResidual(const ScalarT* y, const ScalarT*, const ScalarT*, ScalarT* h) const;
      int  evaluateJacobian() override;

    private:
      static bool                       connectionMap(const Matrix<RealT>& matrix, std::vector<Ends>& ends);
      static RealT                      windingVoltage(const std::vector<Ends>& ends, RealT V);
      InitialNode                       initialNode(IdxT winding, Complex u, Complex series, RealT omega) const;
      void                              setCore();
      void                              initializeMonitor();
      const Model::VariableMonitorBase* getMonitor() const override;

      // Each variable occupies one contiguous block of cores.
      IdxT index(IdxT variable, IdxT core) const
      {
        return variable * num_cores_ + core;
      }

      IdxT numVariables() const
      {
        return num_windings_ == 3 ? CoreT::INTERNAL : static_cast<IdxT>(CoreT::I13);
      }

      void gatherCore(IdxT core, const ScalarT* y, const ScalarT* yp, const ScalarT* w, RealT* x) const;

      using Device<scalar_type, index_type, Transformer, TransformerData>::bus_ports_;
      IdxT                                       num_cores_{3};
      IdxT                                       num_windings_{2};
      std::array<IdxT, WINDINGS>                 widths_{};
      std::vector<std::array<IdxT, CoreT::ENDS>> ends_;
      bool                                       connections_valid_{true};

      RealT                       S_{}, f_b_{}, tap_{1};
      std::array<RealT, WINDINGS> V_{};
      RealT                       R12_{}, R13_{}, R23_{}, X12_{}, X13_{}, X23_{};
      RealT                       I0_{}, P0_{}, knee_{1.2}, Lsat_{}, split_{0.5};
      InitialValue<RealT>         i12_, i13_;
      CoreT                       core_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
