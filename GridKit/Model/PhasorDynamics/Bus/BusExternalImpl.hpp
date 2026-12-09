#include <GridKit/Model/PhasorDynamics/Bus/BusExternal.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief Copy of the parent bus `bus`, with its size and bus ID.
     */
    template <typename scalar_type, typename index_type>
    BusExternal<scalar_type, index_type>::BusExternal(BusBase<ScalarT, IdxT>* bus)
      : bus_(bus)
    {
      size_   = bus->size();
      bus_id_ = bus->busID();
    }

    template <typename scalar_type, typename index_type>
    BusExternal<scalar_type, index_type>::~BusExternal()
    {
    }

    /**
     * @brief Bind the copy to y from offset and take the parent's indices.
     *
     * @pre The parent bus is bound.
     *
     * @return 0 if successful, non-zero otherwise.
     */
    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::bindCopy(VectorT& y, IdxT offset)
    {
      variable_indices_ = bus_->getVariableIndices();
      residual_indices_ = bus_->getResidualIndices();
      return y_.setData(y.getData(memory::HOST) + offset, size_, memory::HOST);
    }

    /**
     * @brief Copy the parent bus voltage.
     */
    template <typename scalar_type, typename index_type>
    void BusExternal<scalar_type, index_type>::copy()
    {
      const ScalarT* parent = bus_->y().getData();
      ScalarT*       data   = y_.getData();
      for (IdxT j = 0; j < size_; ++j)
      {
        data[j] = parent[j];
      }
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::setBusID(IdxT)
    {
      Log::error() << "A bus copy takes its ID from the parent bus\n";
      return 1;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::allocate()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::evaluateResidual()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int BusExternal<scalar_type, index_type>::evaluateJacobian()
    {
      return 0;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
