
#include "DistributedGenerator.hpp"

#include <cmath>
#include <vector>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Constructor for a Distributed Generator
     * @todo Maybe have parameters be templated in. Variables cannot be changed
     * and are unlikely to. Allows for compile time optimizations
     *
     * Calls default ModelEvaluatorImpl constructor.
     */
    template <typename scalar_type, typename index_type>
    DistributedGenerator<scalar_type, index_type>::DistributedGenerator(IdxT                                        id,
                                                                        DistributedGeneratorParameters<RealT, IdxT> parm,
                                                                        bool                                        reference_frame,
                                                                        NodeT*                                      node_ref,
                                                                        NodeT*                                      node_bus)
      : wb_(parm.wb_),
        wc_(parm.wc_),
        mp_(parm.mp_),
        Vn_(parm.Vn_),
        nq_(parm.nq_),
        F_(parm.F_),
        Kiv_(parm.Kiv_),
        Kpv_(parm.Kpv_),
        Kic_(parm.Kic_),
        Kpc_(parm.Kpc_),
        Cf_(parm.Cf_),
        rLf_(parm.rLf_),
        Lf_(parm.Lf_),
        rLc_(parm.rLc_),
        Lc_(parm.Lc_),
        refframe_(reference_frame),
        node_ref_(node_ref),
        node_bus_(node_bus)
    {
      assert(refframe_ || node_ref_->size() == 1);
      assert(node_bus_->size() == 2);
      // internals [Pi, Qi, phi_di, phi_qi, gamma_di, gamma_qi, il_di, il_qi, vo_di, vo_qi, io_di, io_qi, \delta_i]
      // externals [\omega_ref, vba_out, vbb_out]
      size_     = refframe_ ? 15 : 16;
      n_intern_ = refframe_ ? 12 : 13;
      n_extern_ = 3;
      idc_      = id;
      nnz_      = refframe_ ? 73 : 78;

      extern_indices_ = {0, 1, 2};
    }

    template <typename scalar_type, typename index_type>
    DistributedGenerator<scalar_type, index_type>::~DistributedGenerator()
    {
    }

    /**
     * Initialization of the grid model
     */
    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    /*
     * \brief Identify differential variables
     */
    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::tagDifferentiable()
    {
      // All variables are differentials
      std::fill(tag_.begin(), tag_.end(), true);
      return 0;
    }

    /**
     * @brief Compute the absolute tolerance for each variable in the model
     *
     * @param rel_tol The relative tolerance which can be used to pick the
     *        absolute tolerance.
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     * @return int 0 if successful, non-zero otherwise.
     *
     * This represents a "noise" level close to zero for which pure relative
     * error cannot be used.
     */
    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Contributes to the residual of the Distributed Generator
     *
     */
    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateInternalResidual()
    {
      ScalarT omega = wb_ - mp_ * y_int_[0];
      ScalarT delta = refframe_ ? ScalarT(0.0) : y_int_[12];

      // Take incoming voltages to current rotator reference frame
      ScalarT vbd_in = std::cos(delta) * *y_ext_[1] + std::sin(delta) * *y_ext_[2];
      ScalarT vbq_in = -std::sin(delta) * *y_ext_[1] + std::cos(delta) * *y_ext_[2];

      // ### Internal Components ##
      // P and Q equations
      f_int_[0] = -yp_int_[0] + wc_ * (y_int_[8] * y_int_[10] + y_int_[9] * y_int_[11] - y_int_[0]);
      f_int_[1] = -yp_int_[1] + wc_ * (-y_int_[8] * y_int_[11] + y_int_[9] * y_int_[10] - y_int_[1]);

      // Voltage control
      ScalarT vod_star = Vn_ - nq_ * y_int_[1];
      ScalarT voq_star = static_cast<ScalarT>(0.0);

      f_int_[2] = -yp_int_[2] + vod_star - y_int_[8];
      f_int_[3] = -yp_int_[3] + voq_star - y_int_[9];

      ScalarT ild_star = F_ * y_int_[10] - wb_ * Cf_ * y_int_[9] + Kpv_ * (vod_star - y_int_[8]) + Kiv_ * y_int_[2];
      ScalarT ilq_star = F_ * y_int_[11] + wb_ * Cf_ * y_int_[8] + Kpv_ * (voq_star - y_int_[9]) + Kiv_ * y_int_[3];

      // Current control
      f_int_[4] = -yp_int_[4] + ild_star - y_int_[6];
      f_int_[5] = -yp_int_[5] + ilq_star - y_int_[7];

      ScalarT vid_star = -wb_ * Lf_ * y_int_[7] + Kpc_ * (ild_star - y_int_[6]) + Kic_ * y_int_[4];
      ScalarT viq_star = wb_ * Lf_ * y_int_[6] + Kpc_ * (ilq_star - y_int_[7]) + Kic_ * y_int_[5];

      // Output LC Filter
      f_int_[6] = -yp_int_[6] - (rLf_ / Lf_) * y_int_[6] + omega * y_int_[7] + (vid_star - y_int_[8]) / Lf_;
      f_int_[7] = -yp_int_[7] - (rLf_ / Lf_) * y_int_[7] - omega * y_int_[6] + (viq_star - y_int_[9]) / Lf_;

      f_int_[8] = -yp_int_[8] + omega * y_int_[9] + (y_int_[6] - y_int_[10]) / Cf_;
      f_int_[9] = -yp_int_[9] - omega * y_int_[8] + (y_int_[7] - y_int_[11]) / Cf_;

      // Output Connector
      f_int_[10] = -yp_int_[10] - (rLc_ / Lc_) * y_int_[10] + omega * y_int_[11] + (y_int_[8] - vbd_in) / Lc_;
      f_int_[11] = -yp_int_[11] - (rLc_ / Lc_) * y_int_[11] - omega * y_int_[10] + (y_int_[9] - vbq_in) / Lc_;

      // Rotor difference angle
      if (!refframe_)
      {
        f_int_[12] = -yp_int_[12] + omega - *y_ext_[0];
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateExternalResidual()
    {
      ScalarT omega = wb_ - mp_ * y_int_[0];
      ScalarT delta = refframe_ ? ScalarT(0.0) : y_int_[12];

      // ref common ref motor angle
      if (refframe_)
      {
        *f_ext_[0] += omega - *y_ext_[0];
      }

      // output
      // current transformed to common frame
      *f_ext_[1] += std::cos(delta) * y_int_[10] - std::sin(delta) * y_int_[11];
      *f_ext_[2] += std::sin(delta) * y_int_[10] + std::cos(delta) * y_int_[11];
      return 0;
    }

    /**
     * @brief Compute the jacobian of the DistributedGenerator for iteration. dF/dy - \alpha dF/dy'
     *
     * The matrix dF/dy should be
     *
    [ 0,           0,           0,                             0,       0,                0,            0,            0,      0,      0,                 0,                 0,                 0,                 0,          0,          0]
    [ 0,           0,           0,                             0,       0,                0,            0,            0,      0,      0,                 0,                 0,                 0,                 0,          0,          0]
    [ 0,           0,           0,                             0,       0,                0,            0,            0,      0,      0,                 0,                 0,                 0,                 0,          0,          0]
    [-1,           0,           0,                             0,     -mp,                0,            0,            0,      0,      0,                 0,                 0,                 0,                 0,          0,          0]
    [ 0,           0,           0,                             0,     -wc,                0,            0,            0,      0,      0,                 0,                 0,            wc*x15,            wc*x16,     wc*x13,     wc*x14]
    [ 0,           0,           0,                             0,       0,              -wc,            0,            0,      0,      0,                 0,                 0,           -wc*x16,            wc*x15,     wc*x14,    -wc*x13]
    [ 0,           0,           0,                             0,       0,              -nq,            0,            0,      0,      0,                 0,                 0,                -1,                 0,          0,          0]
    [ 0,           0,           0,                             0,       0,                0,            0,            0,      0,      0,                 0,                 0,                 0,                -1,          0,          0]
    [ 0,           0,           0,                             0,       0,          -Kpv*nq,          Kiv,            0,      0,      0,                -1,                 0,              -Kpv,            -Cf*wb,          F,          0]
    [ 0,           0,           0,                             0,       0,                0,            0,          Kiv,      0,      0,                 0,                -1,             Cf*wb,              -Kpv,          0,          F]
    [ 0,           0,           0,                             0, -mp*x12, -(Kpc*Kpv*nq)/Lf, (Kiv*Kpc)/Lf,            0, Kic/Lf,      0, - Kpc/Lf - rLf/Lf,            -mp*x5, -(Kpc*Kpv + 1)/Lf,   -(Cf*Kpc*wb)/Lf, (F*Kpc)/Lf,          0]
    [ 0,           0,           0,                             0,  mp*x11,                0,            0, (Kiv*Kpc)/Lf,      0, Kic/Lf,             mp*x5, - Kpc/Lf - rLf/Lf,    (Cf*Kpc*wb)/Lf, -(Kpc*Kpv + 1)/Lf,          0, (F*Kpc)/Lf]
    [ 0,           0,           0,                             0, -mp*x14,                0,            0,            0,      0,      0,              1/Cf,                 0,                 0,        wb - mp*x5,      -1/Cf,          0]
    [ 0,           0,           0,                             0,  mp*x13,                0,            0,            0,      0,      0,                 0,              1/Cf,        mp*x5 - wb,                 0,          0,      -1/Cf]
    [ 0, -cos(x4)/Lc, -sin(x4)/Lc, -(x3*cos(x4) - x2*sin(x4))/Lc, -mp*x16,                0,            0,            0,      0,      0,                 0,                 0,              1/Lc,                 0,    -rLc/Lc, wb - mp*x5]
    [ 0,  sin(x4)/Lc, -cos(x4)/Lc,  (x2*cos(x4) + x3*sin(x4))/Lc,  mp*x15,                0,            0,            0,      0,      0,                 0,                 0,                 0,              1/Lc, mp*x5 - wb,    -rLc/Lc]
     * 'Generated from MATLAB symbolic'
     *
     * @tparam ScalarT
     * @tparam IdxT
     * @return int
     */
    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateJacobian()
    {
      this->zeroJacMatrix();

      std::vector<IdxT>  ctemp{};
      std::vector<IdxT>  rtemp{};
      std::vector<RealT> valtemp{};

      RealT delta = refframe_ ? RealT(0.0) : static_cast<RealT>(y_int_[12]);

      // r = 0
      if (refframe_)
      {
        rtemp.assign(2, 0);
        ctemp   = {0, 3};
        valtemp = {-1.0, -mp_};
        this->setJacValues(rtemp, ctemp, valtemp);
      }

      // r = 1
      rtemp.assign(2, 1);
      ctemp   = {13, 14};
      valtemp = {std::cos(delta), -std::sin(delta)};
      if (!refframe_)
      {
        rtemp.push_back(1);
        ctemp.push_back(15);
        valtemp.push_back(-std::sin(delta) * static_cast<RealT>(y_int_[10])
                          - std::cos(delta) * static_cast<RealT>(y_int_[11]));
      }
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 2
      rtemp.assign(2, 2);
      ctemp   = {13, 14};
      valtemp = {std::sin(delta), std::cos(delta)};
      if (!refframe_)
      {
        rtemp.push_back(2);
        ctemp.push_back(15);
        valtemp.push_back(std::cos(delta) * static_cast<RealT>(y_int_[10])
                          - std::sin(delta) * static_cast<RealT>(y_int_[11]));
      }
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 3
      rtemp.assign(5, 3);
      ctemp   = {3, 11, 12, 13, 14};
      valtemp = {-wc_ - alpha_,
                 wc_ * static_cast<RealT>(y_int_[10]),
                 wc_ * static_cast<RealT>(y_int_[11]),
                 wc_ * static_cast<RealT>(y_int_[8]),
                 wc_ * static_cast<RealT>(y_int_[9])};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 4
      rtemp.assign(5, 4);
      ctemp   = {4, 11, 12, 13, 14};
      valtemp = {-wc_ - alpha_,
                 -wc_ * static_cast<RealT>(y_int_[11]),
                 wc_ * static_cast<RealT>(y_int_[10]),
                 wc_ * static_cast<RealT>(y_int_[9]),
                 -wc_ * static_cast<RealT>(y_int_[8])};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 5
      rtemp.assign(3, 5);
      ctemp   = {4, 5, 11};
      valtemp = {-nq_, -alpha_, -1.0};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 6
      rtemp.assign(2, 6);
      ctemp   = {6, 12};
      valtemp = {-alpha_, -1.0};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 7
      rtemp.assign(7, 7);
      ctemp   = {4, 5, 7, 9, 11, 12, 13};
      valtemp = {-Kpv_ * nq_, Kiv_, -alpha_, -1.0, -Kpv_, -Cf_ * wb_, F_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 8
      rtemp.assign(6, 8);
      ctemp   = {6, 8, 10, 11, 12, 14};
      valtemp = {Kiv_, -alpha_, -1.0, Cf_ * wb_, -Kpv_, F_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 9
      rtemp.assign(9, 9);
      ctemp   = {3, 4, 5, 7, 9, 10, 11, 12, 13};
      valtemp = {-mp_ * static_cast<RealT>(y_int_[7]),
                 -(Kpc_ * Kpv_ * nq_) / Lf_,
                 (Kpc_ * Kiv_) / Lf_,
                 Kic_ / Lf_,
                 -(Kpc_ + rLf_) / Lf_ - alpha_,
                 -mp_ * static_cast<RealT>(y_int_[0]),
                 -(Kpc_ * Kpv_ + 1.0) / Lf_,
                 -(Cf_ * Kpc_ * wb_) / Lf_,
                 (F_ * Kpc_) / Lf_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 10
      rtemp.assign(8, 10);
      ctemp   = {3, 6, 8, 9, 10, 11, 12, 14};
      valtemp = {mp_ * static_cast<RealT>(y_int_[6]),
                 (Kiv_ * Kpc_) / Lf_,
                 Kic_ / Lf_,
                 mp_ * static_cast<RealT>(y_int_[0]),
                 -(Kpc_ + rLf_) / Lf_ - alpha_,
                 (Cf_ * Kpc_ * wb_) / Lf_,
                 -(Kpc_ * Kpv_ + 1.0) / Lf_,
                 (F_ * Kpc_) / Lf_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 11
      rtemp.assign(5, 11);
      ctemp   = {3, 9, 11, 12, 13};
      valtemp = {-mp_ * static_cast<RealT>(y_int_[9]),
                 1.0 / Cf_,
                 -alpha_,
                 wb_ - mp_ * static_cast<RealT>(y_int_[0]),
                 -1.0 / Cf_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 12
      rtemp.assign(5, 12);
      ctemp   = {3, 10, 11, 12, 14};
      valtemp = {mp_ * static_cast<RealT>(y_int_[8]),
                 1.0 / Cf_,
                 -wb_ + mp_ * static_cast<RealT>(y_int_[0]),
                 -alpha_,
                 -1.0 / Cf_};
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 13
      rtemp.assign(6, 13);
      ctemp   = {1, 2, 3, 11, 13, 14};
      valtemp = {
          (1.0 / Lc_) * -std::cos(delta),
          (1.0 / Lc_) * -std::sin(delta),
          -mp_ * static_cast<RealT>(y_int_[11]),
          1.0 / Lc_,
          -rLc_ / Lc_ - alpha_,
          wb_ - mp_ * static_cast<RealT>(y_int_[0]),
      };
      if (!refframe_)
      {
        rtemp.push_back(13);
        ctemp.push_back(15);
        valtemp.push_back((1.0 / Lc_) * (std::sin(delta) * static_cast<RealT>(*y_ext_[1]) - std::cos(delta) * static_cast<RealT>(*y_ext_[2])));
      }
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 14
      rtemp.assign(6, 14);
      ctemp   = {1, 2, 3, 12, 13, 14};
      valtemp = {
          (1.0 / Lc_) * std::sin(delta),
          (1.0 / Lc_) * -std::cos(delta),
          mp_ * static_cast<RealT>(y_int_[10]),
          1.0 / Lc_,
          -wb_ + mp_ * static_cast<RealT>(y_int_[0]),
          -rLc_ / Lc_ - alpha_,
      };
      if (!refframe_)
      {
        rtemp.push_back(14);
        ctemp.push_back(15);
        valtemp.push_back((1.0 / Lc_) * (std::cos(delta) * static_cast<RealT>(*y_ext_[1]) + std::sin(delta) * static_cast<RealT>(*y_ext_[2])));
      }
      this->setJacValues(rtemp, ctemp, valtemp);

      // r = 15
      if (!refframe_)
      {
        rtemp.assign(3, 15);
        ctemp   = {0, 3, 15};
        valtemp = {-1.0, -mp_, -alpha_};
        this->setJacValues(rtemp, ctemp, valtemp);
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::allocate()
    {
      Component<scalar_type, index_type>::allocate();

      this->setExternalConnectionNodes(0, node_ref_->getNodeConnection(0));
      this->setExternalConnectionNodes(1, node_bus_->getNodeConnection(0));
      this->setExternalConnectionNodes(2, node_bus_->getNodeConnection(1));

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::initializeAdjoint()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateAdjointResidual()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DistributedGenerator<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Component<scalar_type, index_type>* DistributedGenerator<scalar_type, index_type>::clone() const
    {
      return new DistributedGenerator<ScalarT, IdxT>(*this);
    }

    // Available template instantiations
    template class DistributedGenerator<double, long int>;
    template class DistributedGenerator<double, size_t>;
    template class DistributedGenerator<DependencyTracking::Variable, long int>;
    template class DistributedGenerator<DependencyTracking::Variable, size_t>;

  } // namespace PowerElectronics
} // namespace GridKit
