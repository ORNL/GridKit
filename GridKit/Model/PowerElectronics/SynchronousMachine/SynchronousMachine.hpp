
#pragma once

#include <tuple>

#include <GridKit/Model/PowerElectronics/Component.hpp>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Declaration of a SynchronousMachine class.
     *
     */
    template <typename scalar_type, typename index_type>
    class SynchronousMachine : public Component<scalar_type, index_type>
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

    public:
      SynchronousMachine(IdxT id, RealT Lls, std::tuple<RealT, RealT> Llkq, RealT Llfd, RealT Llkd, RealT Lmq, RealT Lmd, RealT Rs, std::tuple<RealT, RealT> Rkq, RealT Rfd, RealT Rkd, RealT RJ, RealT P, RealT mub);
      virtual ~SynchronousMachine();

      int initialize();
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
      RealT                    Lls_;
      std::tuple<RealT, RealT> Llkq_;
      RealT                    Llfd_;
      RealT                    Llkd_;
      RealT                    Lmq_;
      RealT                    Lmd_;
      RealT                    Rs_;
      std::tuple<RealT, RealT> Rkq_;
      RealT                    Rfd_;
      RealT                    Rkd_;
      RealT                    RJ_;
      RealT                    P_;
      RealT                    mub_;
    };
  } // namespace PowerElectronics
} // namespace GridKit
