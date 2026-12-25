/**
 * @file ControllerEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT controller instantiations with Enzyme derivatives.
 */

#include <GridKit/Model/Controller/Esdc1a/Esdc1aImpl.hpp>
#include <GridKit/Model/Controller/Esst1a/Esst1aImpl.hpp>
#include <GridKit/Model/Controller/Esst4b/Esst4bImpl.hpp>
#include <GridKit/Model/Controller/Exst1Pti/Exst1PtiImpl.hpp>
#include <GridKit/Model/Controller/GastPti/GastPtiImpl.hpp>
#include <GridKit/Model/Controller/Ggov1/Ggov1Impl.hpp>
#include <GridKit/Model/Controller/Hygov/HygovImpl.hpp>
#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1Impl.hpp>
#include <GridKit/Model/Controller/Ieeest/IeeestImpl.hpp>
#include <GridKit/Model/Controller/Ieeet1/Ieeet1Impl.hpp>
#include <GridKit/Model/Controller/Reeca/ReecaImpl.hpp>
#include <GridKit/Model/Controller/Reecb/ReecbImpl.hpp>
#include <GridKit/Model/Controller/Repca/RepcaImpl.hpp>
#include <GridKit/Model/Controller/SexsPti/SexsPtiImpl.hpp>
#include <GridKit/Model/Controller/Tgov1/Tgov1Impl.hpp>
#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "ControllerImpl.hpp"
#include "CurrentControl/CurrentControl.hpp"
#include "DcLinkControl/DcLinkControl.hpp"
#include "DcPowerControl/DcPowerControl.hpp"
#include "Esdc1a.hpp"
#include "Esst1a.hpp"
#include "Esst4b.hpp"
#include "Exst1Pti.hpp"
#include "GastPti.hpp"
#include "Ggov1.hpp"
#include "Hygov.hpp"
#include "Ieeeg1.hpp"
#include "Ieeest.hpp"
#include "Ieeet1.hpp"
#include "MmcControl/MmcControl.hpp"
#include "Mppt/Mppt.hpp"
#include "Reeca.hpp"
#include "Reecb.hpp"
#include "Repca.hpp"
#include "SexsPti.hpp"
#include "Tgov1.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Add the residual to the system residual, at the current time.
     *
     * @return 0.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::evaluateResidual()
    {
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Set the Jacobian entries with Enzyme at the current values.
     *
     * @return 0.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    // Available template instantiations
    template class Controller<CurrentControlData, double, size_t>;
    template class Controller<DcLinkControlData, double, size_t>;
    template class Controller<DcPowerControlData, double, size_t>;
    template class Controller<Esdc1aData, double, size_t>;
    template class Controller<Esst1aData, double, size_t>;
    template class Controller<Esst4bData, double, size_t>;
    template class Controller<Exst1PtiData, double, size_t>;
    template class Controller<GastPtiData, double, size_t>;
    template class Controller<Ggov1Data, double, size_t>;
    template class Controller<HygovData, double, size_t>;
    template class Controller<Ieeeg1Data, double, size_t>;
    template class Controller<IeeestData, double, size_t>;
    template class Controller<Ieeet1Data, double, size_t>;
    template class Controller<MmcControlData, double, size_t>;
    template class Controller<MpptData, double, size_t>;
    template class Controller<ReecaData, double, size_t>;
    template class Controller<ReecbData, double, size_t>;
    template class Controller<RepcaData, double, size_t>;
    template class Controller<SexsPtiData, double, size_t>;
    template class Controller<Tgov1Data, double, size_t>;
  } // namespace EMT
} // namespace GridKit
