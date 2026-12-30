
#include "MicrogridBusDQ.hpp"

#include <iostream>
#include <vector>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Constructor for a constant MicrogridBusDQ model
     *
     * Calls default ModelEvaluatorImpl constructor.
     *
     * In DQ space
     * Each microgrid line has a virtual resistance RN
     * Model is from paper: "Modeling, Analysis and Testing of Autonomous Operation
     * of an Inverter-Based Microgrid", Nagaraju Pogaku, Milan Prodanovic, and
     * Timothy C. Green, Section E
     */
    template <typename scalar_type, typename index_type>
    MicrogridBusDQ<scalar_type, index_type>::MicrogridBusDQ(IdxT id, RealT RN, NodeT* node1)
      : RN_(RN), node1_(node1)
    {
      assert(node1_->size() == 2);
      // externals [vbus_d, vbus_q]
      size_           = 2;
      n_intern_       = 0;
      n_extern_       = 2;
      extern_indices_ = {0, 1};
      idc_            = id;
      nnz_            = 2;
    }

    template <typename scalar_type, typename index_type>
    MicrogridBusDQ<scalar_type, index_type>::~MicrogridBusDQ()
    {
    }

    /**
     * Initialization of the grid model
     */
    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    /// There are no internal variables in this component, so \ref tag_ can be set arbitrarily.
    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::tagDifferentiable()
    {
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
    int MicrogridBusDQ<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateInternalResidual()
    {
      return 0;
    }

    /**
     * @brief Evaluate residual
     * This model has "Virtual resistors". The voltage of the bus divided by its virtual resistance.
     * The components are external to allow for outside components to add inductances to the terms.
     *
     * reference to equations in class header
     *
     */
    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateExternalResidual()
    {
      // bus voltage
      *f_ext_[0] += -*y_ext_[0] / RN_;
      *f_ext_[1] += -*y_ext_[1] / RN_;

      return 0;
    }

    /**
     * @brief Generate Jacobian
     *
     * @tparam ScalarT
     * @tparam IdxT
     * @return int
     */
    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateJacobian()
    {
      this->zeroJacMatrix();

      // Create dF/dy
      std::vector<IdxT>  rtemp{0, 1};
      std::vector<IdxT>  ctemp{0, 1};
      std::vector<RealT> vals{-1.0 / RN_, -1.0 / RN_};
      this->setJacValues(rtemp, ctemp, vals);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::allocate()
    {
      Component<scalar_type, index_type>::allocate();

      this->setExternalConnectionNodes(0, node1_->getNodeConnection(0));
      this->setExternalConnectionNodes(1, node1_->getNodeConnection(1));

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::initializeAdjoint()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateAdjointResidual()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MicrogridBusDQ<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Component<scalar_type, index_type>* MicrogridBusDQ<scalar_type, index_type>::clone() const
    {
      return new MicrogridBusDQ<ScalarT, IdxT>(*this);
    }

    // Available template instantiations
    template class MicrogridBusDQ<double, long int>;
    template class MicrogridBusDQ<double, size_t>;
    template class MicrogridBusDQ<DependencyTracking::Variable, long int>;
    template class MicrogridBusDQ<DependencyTracking::Variable, size_t>;

  } // namespace PowerElectronics
} // namespace GridKit
