
#pragma once

#include <GridKit/Model/PowerElectronics/Component.hpp>
#include <GridKit/Model/PowerElectronics/NodeBase.hpp>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Declaration of a DistributedGenerator parameter struct.
     *
     */
    template <typename RealT, typename IdxT>
    struct DistributedGeneratorParameters
    {
      RealT wb_;
      RealT wc_;
      RealT mp_;
      RealT Vn_;
      RealT nq_;
      RealT F_;
      RealT Kiv_;
      RealT Kpv_;
      RealT Kic_;
      RealT Kpc_;
      RealT Cf_;
      RealT rLf_;
      RealT Lf_;
      RealT rLc_;
      RealT Lc_;
    };

    /*!
     * @brief Declaration of a DistributedGenerator class.
     *
     */
    template <typename scalar_type, typename index_type>
    class DistributedGenerator : public Component<scalar_type, index_type>
    {

      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_ext_;
      using Component<scalar_type, index_type>::y_int_;
      using Component<scalar_type, index_type>::yp_ext_;
      using Component<scalar_type, index_type>::yp_int_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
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
      DistributedGenerator(IdxT                                        id,
                           DistributedGeneratorParameters<RealT, IdxT> parm,
                           bool                                        reference_frame,
                           NodeT*                                      node_ref,
                           NodeT*                                      node_bus);
      virtual ~DistributedGenerator();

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
      RealT wb_;
      RealT wc_;
      RealT mp_;
      RealT Vn_;
      RealT nq_;
      RealT F_;
      RealT Kiv_;
      RealT Kpv_;
      RealT Kic_;
      RealT Kpc_;
      RealT Cf_;
      RealT rLf_;
      RealT Lf_;
      RealT rLc_;
      RealT Lc_;
      bool  refframe_;

      NodeT* node_ref_;
      NodeT* node_bus_;
    };
  } // namespace PowerElectronics
} // namespace GridKit
