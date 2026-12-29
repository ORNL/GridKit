
#pragma once

#include <GridKit/Model/PowerElectronics/Component.hpp>
#include <GridKit/Model/PowerElectronics/NodeBase.hpp>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Declaration of a passive MicrogridLoad class.
     *
     */
    template <typename scalar_type, typename index_type>
    class MicrogridLoad : public Component<scalar_type, index_type>
    {

      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_ext_;
      using Component<scalar_type, index_type>::y_int_;
      using Component<scalar_type, index_type>::yp_ext_;
      using Component<scalar_type, index_type>::yp_int_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::f_ext_;
      using Component<scalar_type, index_type>::f_int_;
      using Component<scalar_type, index_type>::g_;
      using Component<scalar_type, index_type>::yB_;
      using Component<scalar_type, index_type>::ypB_;
      using Component<scalar_type, index_type>::fB_;
      using Component<scalar_type, index_type>::gB_;
      using Component<scalar_type, index_type>::param_;
      using Component<scalar_type, index_type>::idc_;

      using Component<scalar_type, index_type>::extern_indices_;
      using Component<scalar_type, index_type>::n_extern_;
      using Component<scalar_type, index_type>::n_intern_;

    private:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;
      using NodeT   = typename PowerElectronics::NodeBase<ScalarT, IdxT>;

    public:
      MicrogridLoad(IdxT id, RealT R, RealT L, NodeT* node_ref, NodeT* node_bus);
      virtual ~MicrogridLoad();

      int initialize();
      int allocate() final;
      int tagDifferentiable();
      int setAbsoluteTolerance(RealT);
      int evaluateInternalResidual() final;
      int evaluateExternalResidual() final;
      int evaluateJacobian();
      int evaluateIntegrand();

      int initializeAdjoint();
      int evaluateAdjointResidual();
      // int evaluateAdjointJacobian();
      int evaluateAdjointIntegrand();

      Component<ScalarT, IdxT>* clone() const;

    private:
      RealT  R_;
      RealT  L_;
      NodeT* node_ref_;
      NodeT* node_bus_;
    };
  } // namespace PowerElectronics
} // namespace GridKit
