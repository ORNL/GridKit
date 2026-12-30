
#include "Inductor.hpp"

#include <cstddef>
#include <vector>

namespace GridKit
{
  namespace PowerElectronics
  {
    /*!
     * @brief Constructor for a inductor
     *
     * Calls default ModelEvaluatorImpl constructor.
     */
    template <typename scalar_type, typename index_type>
    Inductor<scalar_type, index_type>::Inductor(IdxT id, RealT L, NodeT* node1, NodeT* node2)
      : L_(L), node1_(node1), node2_(node2)
    {
      assert(node1_->size() == 1);
      assert(node2_->size() == 1);
      size_           = 3;
      n_intern_       = 1;
      n_extern_       = 2;
      extern_indices_ = {0, 1};
      idc_            = id;
      nnz_            = 5;
    }

    template <typename scalar_type, typename index_type>
    Inductor<scalar_type, index_type>::~Inductor()
    {
    }

    /**
     * Initialization of the grid model
     */
    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    /*
     * \brief Identify differential variables
     */
    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::tagDifferentiable()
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
    int Inductor<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Compute the residual of the component
     *
     */
    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateInternalResidual()
    {
      f_int_[0] = -L_ * yp_int_[0] + *y_ext_[1] - *y_ext_[0];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateExternalResidual()
    {
      // input
      *f_ext_[0] += -y_int_[0];
      // output
      *f_ext_[1] += y_int_[0];
      return 0;
    }

    /**
     * @brief Evaluate the jacobian of the component
     *
     * @tparam ScalarT
     * @tparam IdxT
     * @return int
     */
    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateJacobian()
    {
      this->zeroJacMatrix();

      // Create dF/dy
      std::vector<IdxT>  rcord{0, 1, 2, 2, 2};
      std::vector<IdxT>  ccord{2, 2, 0, 1, 2};
      std::vector<RealT> vals{-1.0, 1.0, -1.0, 1.0, -L_ * alpha_};
      this->setJacValues(rcord, ccord, vals);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::allocate()
    {
      Component<scalar_type, index_type>::allocate();
      this->setExternalConnectionNodes(0, node1_->getNodeConnection(0));
      this->setExternalConnectionNodes(1, node2_->getNodeConnection(0));

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::initializeAdjoint()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateAdjointResidual()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Inductor<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Component<scalar_type, index_type>* Inductor<scalar_type, index_type>::clone() const
    {
      return new Inductor<ScalarT, IdxT>(*this);
    }

    // Available template instantiations
    template class Inductor<double, long int>;
    template class Inductor<double, size_t>;
    template class Inductor<DependencyTracking::Variable, long int>;
    template class Inductor<DependencyTracking::Variable, size_t>;

  } // namespace PowerElectronics
} // namespace GridKit
