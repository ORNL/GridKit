/**
 * @file Ac11cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC11C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11cData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a AC11C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac11c<scalar_type, index_type>::Ac11c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac11cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac11cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac11cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac11c<scalar_type, index_type>::~Ac11c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac11cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC11C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac11c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac11c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(KPU_ > ZERO<RealT>, "KPU must be positive");
        checks.check(KPO_ > ZERO<RealT>, "KPO must be positive");
        checks.check(Kb_ > ZERO<RealT>, "Kb must be positive");
        checks.check(KP_ > ZERO<RealT>, "KP must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(VRmin_ < VRmax_, "VRmin must be less than VRmax");
        checks.check(VRSmin_ < VRSmax_, "VRSmin must be less than VRSmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(3), "VOS must be 0, 1, 2, or 3");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac11cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac11cSignalInputs::ir>().connected() && ports_.in.template get<Ac11cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac11cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac11c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Ac11cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac11cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac11cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac11cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vb1  = Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        const ScalarT vi   = KBOOST_ + std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const ScalarT vb2  = Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        const ScalarT bst  = boost_on_ * Math::sigmoid(VBOOST_ - ec);
        const ScalarT esum = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhc  = ec + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        const ScalarT va   = (vfe - bst * vb2) / vb1;
        const ScalarT xp{ZERO<RealT>};
        const ScalarT vlv2  = va - Math::clamp(xp, VRSmin_, VRSmax_);
        const ScalarT vhv1  = vhc - ec;
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - voel);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vlv2 - voel);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(vuel - esum);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vlv2);
        const ScalarT lim   = ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3);
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT er    = vlv1 + (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        const ScalarT wr    = (ONE<RealT> + Kb_) * er;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XB]    = ZERO<RealT>;
        y[XN]    = vlv2;
        y[XBP]   = ZERO<RealT>;
        y[XP]    = xp;
        y[XU]    = vlv2;
        y[XO]    = vlv2;
        y[LIM]   = lim;
        y[BST]   = bst;
        y[VHC]   = vhc;
        y[UN]    = Kpa_ * wr + vlv2;
        y[UU]    = KPU_ * wr + vlv2;
        y[UO]    = KPO_ * er + vlv2;
        y[VR]    = vlv2;
        y[VHV2]  = vlv2;
        y[VA]    = va;
        y[VB1]   = vb1;
        y[VB2]   = vb2;
        y[EFE]   = vfe;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(KC_ * ifd / ve);
        y[EFD]   = efd_;

        w[IFD]     = ScalarT{ifd_};
        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[VREF]    = ScalarT{vref_};
        w[VS]      = ScalarT{vs_};
        w[VUEL]    = ScalarT{vuel_};
        w[VOEL]    = ScalarT{voel_};
        w[VSCL]    = ScalarT{vscl_};
        w[VSCLUEL] = ScalarT{vscluel_};
        w[VSCLOEL] = ScalarT{vscloel_};

        w_.setDataUpdated();
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XB]  = true;
        tag_[XN]  = true;
        tag_[XBP] = true;
        tag_[XP]  = true;
        tag_[XU]  = true;
        tag_[XO]  = true;
        tag_[LIM] = true;
        tag_[BST] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac11c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac11c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xb    = y[XB];
        const ScalarT xn    = y[XN];
        const ScalarT xbp   = y[XBP];
        const ScalarT xp    = y[XP];
        const ScalarT xu    = y[XU];
        const ScalarT xo    = y[XO];
        const ScalarT lim   = y[LIM];
        const ScalarT bst   = y[BST];
        const ScalarT vhc   = y[VHC];
        const ScalarT un    = y[UN];
        const ScalarT uu    = y[UU];
        const ScalarT uo    = y[UO];
        const ScalarT vr    = y[VR];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT va    = y[VA];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xb_dot  = yp[XB];
        const ScalarT xn_dot  = yp[XN];
        const ScalarT xbp_dot = yp[XBP];
        const ScalarT xp_dot  = yp[XP];
        const ScalarT xu_dot  = yp[XU];
        const ScalarT xo_dot  = yp[XO];
        const ScalarT lim_dot = yp[LIM];
        const ScalarT bst_dot = yp[BST];

        const ScalarT ifd     = w[IFD];
        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT esum  = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vh1   = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhv1  = vhc - vc;
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(vuel - esum);
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - voel);
        const ScalarT er    = vlv1 + (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        const ScalarT wr    = (ONE<RealT> + Kb_) * er - Kb_ * xb;
        const ScalarT usel  = un + uact * (uu - un);
        const ScalarT vh2   = vr + uel3_ * vuel_on_ * (Math::max(vr, vuel) - vr);
        const ScalarT vl2   = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2  = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const ScalarT ep    = (vos2_ * lim + vos3_) * vs;
        const ScalarT wp    = (ONE<RealT> + Kb_) * ep - Kb_ * xbp;
        const ScalarT up    = Kpa_ * wp + xp;
        const ScalarT ver1  = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1  = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1   = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi    = KBOOST_ + std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XB]    = -xb_dot + Kb_ / Tb_ * (er - xb);
        f[XN]    = -xn_dot + Math::antiwindup(un, Kpa_ / Tia_ * wr, VRmin_, VRmax_);
        f[XBP]   = -xbp_dot + Kb_ / Tb_ * (ep - xbp);
        f[XP]    = -xp_dot + Math::antiwindup(up, Kpa_ / Tia_ * wp, VRSmin_, VRSmax_);
        f[XU]    = -xu_dot + Math::antiwindup(uu, KPU_ / TIU_ * wr, VRmin_, VRmax_);
        f[XO]    = -xo_dot + Math::antiwindup(uo, KPO_ / TIO_ * er, VRmin_, VRmax_);
        f[LIM]   = -lim_dot + (ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3) - lim) / t_lim_;
        f[BST]   = -bst_dot + (boost_on_ * Math::sigmoid(VBOOST_ - ec) - bst) / t_lim_;
        f[VHC]   = -vhc + vc + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        f[UN]    = -un + Kpa_ * wr + xn;
        f[UU]    = -uu + KPU_ * wr + xu;
        f[UO]    = -uo + KPO_ * er + xo;
        f[VR]    = -vr + Math::clamp(usel + oact * (uo - usel), VRmin_, VRmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VA]    = -va + Math::clamp(vlv2 + Math::clamp(up, VRSmin_, VRSmax_), VaMin_, VaMax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + va * vb1 + bst * vb2;
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(KC_ * ifd / ve);
        f[EFD]   = -efd + vrect;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac11c");
        const Model::ParameterReader    reader(data, "Ac11c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        ve_      = initial_values.requireReal(InitialValue::ve);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Tia_    = reader.readNonNegative(Params::Tia).value_or(Tia_);
        KPU_    = reader.readReal(Params::KPU).value_or(KPU_);
        TIU_    = reader.readNonNegative(Params::TIU).value_or(TIU_);
        Kb_     = reader.readReal(Params::Kb).value_or(Kb_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        KPO_    = reader.readReal(Params::KPO).value_or(KPO_);
        TIO_    = reader.readNonNegative(Params::TIO).value_or(TIO_);
        VRSmax_ = reader.readReal(Params::VRSmax).value_or(VRSmax_);
        VRSmin_ = reader.readReal(Params::VRSmin).value_or(VRSmin_);
        VRmax_  = reader.readReal(Params::VRmax).value_or(VRmax_);
        VRmin_  = reader.readReal(Params::VRmin).value_or(VRmin_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        KP_     = reader.readNonNegative(Params::KP).value_or(KP_);
        KI_     = reader.readNonNegative(Params::KI).value_or(KI_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        VbMax1_ = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        KI2_    = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC2_    = reader.readNonNegative(Params::KC2).value_or(KC2_);
        VbMax2_ = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        KBOOST_ = reader.readNonNegative(Params::KBOOST).value_or(KBOOST_);
        VBOOST_ = reader.readNonNegative(Params::VBOOST).value_or(VBOOST_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[EFE]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[VB1]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[VB2]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC11C_MANIFEST>({&Tr_, &Tia_, &TIU_, &Tb_, &TIO_, &Te_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(3))
        {
          vos3_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * KP_ * std::cos(theta);
        gvi_              = src_on_ * KP_ * std::sin(theta);
        gir_              = src_on_ * KI_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = KP_ - src_on_ * KP_;
        if (VBOOST_ > ZERO<RealT>)
        {
          boost_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        t_lim_  = static_cast<RealT>(0.001);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
