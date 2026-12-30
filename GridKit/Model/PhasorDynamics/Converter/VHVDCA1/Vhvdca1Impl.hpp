/**
 * @file Vhvdca1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VHVDCA1 converter model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDCA1/Vhvdca1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDCA1/Vhvdca1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a VHVDCA1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vhvdca1<scalar_type, index_type>::Vhvdca1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Vhvdca1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdca1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdca1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Vhvdca1<scalar_type, index_type>::~Vhvdca1() = default;

      /**
       * @brief Allocate the model vectors
       */
      template <typename scalar_type, typename index_type>
      int Vhvdca1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        return 0;
      }

      /**
       * @brief Validate the VHVDCA1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vhvdca1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vhvdca1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(ACMVABase1_ > ZERO<RealT> && ACMVABase2_ > ZERO<RealT>, "ACMVABase1 and ACMVABase2 must be positive");
        checks.check(Vdcrated_ > ZERO<RealT>, "Vdcrated must be positive");
        checks.check(C1_ >= CAPACITANCE_MINIMUM && C2_ >= CAPACITANCE_MINIMUM, "C1 and C2 must be at least 5");
        checks.check(Ldc_ > ZERO<RealT> || Rdc_ >= RESISTANCE_MINIMUM, "Rdc must be at least 0.01 if Ldc is 0");
        checks.check(R1a_ + X1a_ > ZERO<RealT>, "R1a or X1a must be positive");
        checks.check(KVdc2CH_ <= ZERO<RealT>, "KVdc2CH must not be positive");
        checks.check(ZERO<RealT> <= KIdc2CH_ && KIdc2CH_ <= ONE<RealT>, "KIdc2CH must be between 0 and 1");
        checks.check(0 <= Qmode1Flag_ && Qmode1Flag_ <= 2, "Qmode1Flag must be 0, 1, or 2");
        checks.check(0 <= Qmode2Flag_ && Qmode2Flag_ <= 2, "Qmode2Flag must be 0, 1, or 2");
        checks.check(ZERO<RealT> < pf1min_ && pf1min_ <= ONE<RealT> && ZERO<RealT> < pf1max_ && pf1max_ <= ONE<RealT>, "pf1min and pf1max must be positive and at most 1");
        checks.check(ZERO<RealT> < pf2min_ && pf2min_ <= ONE<RealT> && ZERO<RealT> < pf2max_ && pf2max_ <= ONE<RealT>, "pf2min and pf2max must be positive and at most 1");
        checks.check(Qac1min_ < Qac1max_ && Qac2min_ < Qac2max_, "Qac1min and Qac2min must be less than Qac1max and Qac2max");
        checks.check(Vc1minw_ < Vc1maxw_, "Vc1minw must be less than Vc1maxw");
        checks.check(DIq1ctrlmax_ > ZERO<RealT> && Iq1ctrlmax_ > ZERO<RealT> && Iq1max_ > ZERO<RealT>, "DIq1ctrlmax, Iq1ctrlmax, and Iq1max must be positive");
        checks.check(DIq2ctrlmax_ > ZERO<RealT> && Iq2ctrlmax_ > ZERO<RealT> && Iq2max_ > ZERO<RealT>, "DIq2ctrlmax, Iq2ctrlmax, and Iq2max must be positive");
        checks.check(dVac1th1_ > ZERO<RealT> && dVac1th2_ > ZERO<RealT> && dVac2th1_ > ZERO<RealT> && dVac2th2_ > ZERO<RealT>, "dVac1th1, dVac1th2, dVac2th1, and dVac2th2 must be positive");
        checks.check(DId1ctrlmax_ > ZERO<RealT> && DId2ctrlmax_ > ZERO<RealT>, "DId1ctrlmax and DId2ctrlmax must be positive");
        checks.check(DVac1max_ > ZERO<RealT> && DVac2max_ > ZERO<RealT>, "DVac1max and DVac2max must be positive");
        checks.check(Iq1ctrlmaxw_ > ZERO<RealT> && Iq1maxw_ > ZERO<RealT> && KiIac1w_ > ZERO<RealT>, "Iq1ctrlmaxw, Iq1maxw, and KiIac1w must be positive");
        checks.check(Idc2CHmax_ > ZERO<RealT> && InomCH_ > ZERO<RealT> && ECHmax_ > ZERO<RealT>, "Idc2CHmax, InomCH, and ECHmax must be positive");
        checks.check(Id1refrateup_ > ZERO<RealT> && Id1refratedown_ < ZERO<RealT>, "Id1refrateup must be positive and Id1refratedown negative");
        checks.check(Id2refrateup_ > ZERO<RealT> && Id2refratedown_ < ZERO<RealT>, "Id2refrateup must be positive and Id2refratedown negative");
        checks.check(Qac1refrateup_ > ZERO<RealT> && Qac1refratedown_ < ZERO<RealT>, "Qac1refrateup must be positive and Qac1refratedown negative");
        checks.check(Qac2refrateup_ > ZERO<RealT> && Qac2refratedown_ < ZERO<RealT>, "Qac2refrateup must be positive and Qac2refratedown negative");
        checks.check(Pac2refrateup_ > ZERO<RealT> && Pac2refratedown_ < ZERO<RealT>, "Pac2refrateup must be positive and Pac2refratedown negative");
        checks.check(Vac1X1_ < Vac1X2_ && Vac1X2_ < Vac1X3_ && Vac1X3_ < Vac1X4_ && Vac1X4_ < Vac1X5_ && Vac1X5_ < Vac1X6_, "Vac1X1 to Vac1X6 must be increasing");
        checks.check(Vac2X1_ < Vac2X2_ && Vac2X2_ < Vac2X3_ && Vac2X3_ < Vac2X4_ && Vac2X4_ < Vac2X5_ && Vac2X5_ < Vac2X6_, "Vac2X1 to Vac2X6 must be increasing");
        checks.check(Vdc2X1min_ < Vdc2X2min_ && Vdc2X1max_ < Vdc2X2max_, "Vdc2X1min and Vdc2X1max must be less than Vdc2X2min and Vdc2X2max");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vhvdca1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Vhvdca1: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();

        w[PREF]   = ScalarT{pref_};
        w[UDCREF] = ScalarT{udcref_};
        w[VREF1]  = ScalarT{vref1_};
        w[VREF2]  = ScalarT{vref2_};
        w[QREF1]  = ScalarT{qref1_};
        w[QREF2]  = ScalarT{qref2_};
        w[QPREF1] = ScalarT{qpref1_};
        w[QPREF2] = ScalarT{qpref2_};
        w_.setDataUpdated();

        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT ec1 = voltage(vr1, vi1);
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT ec2 = voltage(vr2, vi2);

        const ScalarT ir1{this->toComponentBase(ir1_)};
        const ScalarT ii1{this->toComponentBase(ii1_)};
        const ScalarT p1 = vr1 * ir1 + vi1 * ii1;
        const ScalarT q1 = vi1 * ir1 - vr1 * ii1;
        const ScalarT ir2{this->toComponentBase(ir2_) * ks_};
        const ScalarT ii2{this->toComponentBase(ii2_) * ks_};
        const ScalarT p2 = vr2 * ir2 + vi2 * ii2;
        const ScalarT q2 = vi2 * ir2 - vr2 * ii2;

        const ScalarT uref{udcref_ / Vdcrated_};
        const ScalarT uh = uref + VOLTAGE_FLOOR4 / (uref * uref * uref);
        const ScalarT pc = s_p_ * p1 + s_i_ * ratio2_ * p2;
        const RealT   a  = s_p_ * a1_ + s_i_ * a2_;
        const RealT   c  = s_p_ * c1_ + s_i_ * c2_;
        RealT         b  = s_p_ * b1_ + s_i_ * b2_;
        if (pc + a <= ZERO<RealT>)
        {
          b = -b;
        }
        const ScalarT ic = std::min(-(pc + a) / (uh - b), -(pc + c) / uh);
        const ScalarT il = (s_p_ - s_i_) * ic;
        const ScalarT u1 = uref + s_i_ * rline_ * il;
        const ScalarT u2 = u1 - rline_ * il;

        const ScalarT z1  = limit(ScalarT{s_f1_ * qpref1_}, zmin1_, zmax1_);
        const ScalarT z2  = limit(ScalarT{s_f2_ * qpref2_}, zmin2_, zmax2_);
        const ScalarT qr1 = reactiveSetpoint(ScalarT{this->toComponentBase(qref1_)}, z1, p1, s_f1_, Qac1min_, Qac1max_);
        const ScalarT qr2 = reactiveSetpoint(ScalarT{this->toComponentBase(qref2_) * ks_}, z2, p2, s_f2_, Qac2min_, Qac2max_);
        const ScalarT yv2 = currentTable(ec2, Id2maxY1AC_, vtab2_, mtab2_);

        const ScalarT exr = vr1 + R1a_ * ir1 - X1a_ * ii1;
        const ScalarT exi = vi1 + R1a_ * ii1 + X1a_ * ir1;
        const ScalarT ex  = voltage(exr, exi);
        er0_              = static_cast<RealT>(exr / ex);
        ei0_              = static_cast<RealT>(exi / ex);

        y[U1]     = u1;
        y[U2]     = u2;
        y[UC]     = HALF<RealT> * (u1 + u2);
        y[IL1]    = il;
        y[IL2]    = il;
        y[ECH]    = ZERO<RealT>;
        y[XFB]    = ZERO<RealT>;
        y[XCH]    = ZERO<RealT>;
        y[DELTA1] = std::atan2(vi1, vr1);
        y[DELTA2] = std::atan2(vi2, vr2);
        y[XV1]    = s_v1_ * (q1 - qr1);
        y[XV2]    = s_v2_ * (q2 - qr2);
        y[QR1]    = qr1;
        y[QR2]    = qr2;
        y[VM1]    = ec1;
        y[VM2]    = ec2;
        y[PM1]    = p1;
        y[PM2]    = p2;
        y[XD]     = ZERO<RealT>;
        y[IFILT]  = s_p_ * p1 / ec1 + s_i_ * p2 / ec2;
        y[XQ1]    = s_i_ * q1 / ec1;
        y[XQ2]    = ZERO<RealT>;
        y[VL1]    = ec1;
        y[VL2]    = ec2;
        y[VS1]    = ec1;
        y[VS2]    = ec2;
        y[VT1]    = ec1;
        y[VT2]    = ec2;
        y[IDMAX1] = currentTable(ec1, Id1maxY1AC_, vtab1_, mtab1_);
        y[IDMAX2] = upperCurrent(yv2, u2);
        y[EX]     = ex;
        y[XX]     = ZERO<RealT>;
        y[IDMIN2] = lowerCurrent(yv2, u2);
        y[XP]     = ZERO<RealT>;
        y[PR]     = this->toComponentBase(pref_) * ks_;
        y[SA1]    = ZERO<RealT>;
        y[SA2]    = ZERO<RealT>;
        y[SB1]    = ZERO<RealT>;
        y[SB2]    = ZERO<RealT>;
        y[S]      = ZERO<RealT>;
        y[LOSS1]  = converterLoss(il, a1_, b1_, c1_);
        y[LOSS2]  = converterLoss(il, a2_, b2_, c2_);
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[IR1] = ScalarT{ir1_};
        h[II1] = ScalarT{ii1_};
        h[IR2] = ScalarT{ir2_};
        h[II2] = ScalarT{ii2_};
        h_.setDataUpdated();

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
      int Vhvdca1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[U1]     = in_service_;
        tag_[U2]     = in_service_;
        tag_[UC]     = in_service_;
        tag_[IL1]    = in_service_;
        tag_[IL2]    = in_service_;
        tag_[ECH]    = in_service_;
        tag_[XFB]    = in_service_;
        tag_[XCH]    = in_service_;
        tag_[DELTA1] = in_service_;
        tag_[DELTA2] = in_service_;
        tag_[XV1]    = in_service_;
        tag_[XV2]    = in_service_;
        tag_[QR1]    = in_service_;
        tag_[QR2]    = in_service_;
        tag_[VM1]    = in_service_;
        tag_[VM2]    = in_service_;
        tag_[PM1]    = in_service_;
        tag_[PM2]    = in_service_;
        tag_[XD]     = in_service_;
        tag_[IFILT]  = in_service_;
        tag_[XQ1]    = in_service_;
        tag_[XQ2]    = in_service_;
        tag_[VL1]    = in_service_;
        tag_[VL2]    = in_service_;
        tag_[VS1]    = in_service_;
        tag_[VS2]    = in_service_;
        tag_[VT1]    = in_service_;
        tag_[VT2]    = in_service_;
        tag_[IDMAX1] = in_service_;
        tag_[IDMAX2] = in_service_;
        tag_[EX]     = in_service_;
        tag_[XX]     = in_service_;
        tag_[IDMIN2] = in_service_;
        tag_[XP]     = in_service_;
        tag_[PR]     = in_service_;
        tag_[SA1]    = in_service_;
        tag_[SA2]    = in_service_;
        tag_[SB1]    = in_service_;
        tag_[SB2]    = in_service_;
        tag_[S]      = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Vhvdca1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
        bus1.setVoltageIndices(&w_indices[VR1]);
        bus1.setCurrentIndices(&h_indices[IR1], &h_.getData()[IR1]);
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        bus2.setVoltageIndices(&w_indices[VR2]);
        bus2.setCurrentIndices(&h_indices[IR2], &h_.getData()[IR2]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vhvdca1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w    = w_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vhvdca1<scalar_type, index_type>::scatter()
      {
        const auto* h    = h_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        if (bus1.canScatter())
        {
          bus1->Ir() += h[IR1];
          bus1->Ii() += h[II1];
        }
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        if (bus2.canScatter())
        {
          bus2->Ir() += h[IR2];
          bus2->Ii() += h[II2];
        }
      }

      template <typename scalar_type, typename index_type>
      int Vhvdca1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vhvdca1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdca1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT u1     = y[U1];
        const ScalarT u2     = y[U2];
        const ScalarT uc     = y[UC];
        const ScalarT il1    = y[IL1];
        const ScalarT il2    = y[IL2];
        const ScalarT ech    = y[ECH];
        const ScalarT xfb    = y[XFB];
        const ScalarT xch    = y[XCH];
        const ScalarT delta1 = y[DELTA1];
        const ScalarT delta2 = y[DELTA2];
        const ScalarT xv1    = y[XV1];
        const ScalarT xv2    = y[XV2];
        const ScalarT qr1    = y[QR1];
        const ScalarT qr2    = y[QR2];
        const ScalarT vm1    = y[VM1];
        const ScalarT vm2    = y[VM2];
        const ScalarT pm1    = y[PM1];
        const ScalarT pm2    = y[PM2];
        const ScalarT xd     = y[XD];
        const ScalarT ifilt  = y[IFILT];
        const ScalarT xq1    = y[XQ1];
        const ScalarT xq2    = y[XQ2];
        const ScalarT vl1    = y[VL1];
        const ScalarT vl2    = y[VL2];
        const ScalarT vs1    = y[VS1];
        const ScalarT vs2    = y[VS2];
        const ScalarT vt1    = y[VT1];
        const ScalarT vt2    = y[VT2];
        const ScalarT idmax1 = y[IDMAX1];
        const ScalarT idmax2 = y[IDMAX2];
        const ScalarT ex     = y[EX];
        const ScalarT xx     = y[XX];
        const ScalarT idmin2 = y[IDMIN2];
        const ScalarT xp     = y[XP];
        const ScalarT pr     = y[PR];
        const ScalarT sa1    = y[SA1];
        const ScalarT sa2    = y[SA2];
        const ScalarT sb1    = y[SB1];
        const ScalarT sb2    = y[SB2];
        const ScalarT s      = y[S];
        const ScalarT loss1  = y[LOSS1];
        const ScalarT loss2  = y[LOSS2];

        const ScalarT u1_dot     = yp[U1];
        const ScalarT u2_dot     = yp[U2];
        const ScalarT uc_dot     = yp[UC];
        const ScalarT il1_dot    = yp[IL1];
        const ScalarT il2_dot    = yp[IL2];
        const ScalarT ech_dot    = yp[ECH];
        const ScalarT xfb_dot    = yp[XFB];
        const ScalarT xch_dot    = yp[XCH];
        const ScalarT delta1_dot = yp[DELTA1];
        const ScalarT delta2_dot = yp[DELTA2];
        const ScalarT xv1_dot    = yp[XV1];
        const ScalarT xv2_dot    = yp[XV2];
        const ScalarT qr1_dot    = yp[QR1];
        const ScalarT qr2_dot    = yp[QR2];
        const ScalarT vm1_dot    = yp[VM1];
        const ScalarT vm2_dot    = yp[VM2];
        const ScalarT pm1_dot    = yp[PM1];
        const ScalarT pm2_dot    = yp[PM2];
        const ScalarT xd_dot     = yp[XD];
        const ScalarT ifilt_dot  = yp[IFILT];
        const ScalarT xq1_dot    = yp[XQ1];
        const ScalarT xq2_dot    = yp[XQ2];
        const ScalarT vl1_dot    = yp[VL1];
        const ScalarT vl2_dot    = yp[VL2];
        const ScalarT vs1_dot    = yp[VS1];
        const ScalarT vs2_dot    = yp[VS2];
        const ScalarT vt1_dot    = yp[VT1];
        const ScalarT vt2_dot    = yp[VT2];
        const ScalarT idmax1_dot = yp[IDMAX1];
        const ScalarT idmax2_dot = yp[IDMAX2];
        const ScalarT ex_dot     = yp[EX];
        const ScalarT xx_dot     = yp[XX];
        const ScalarT idmin2_dot = yp[IDMIN2];
        const ScalarT xp_dot     = yp[XP];
        const ScalarT pr_dot     = yp[PR];
        const ScalarT sa1_dot    = yp[SA1];
        const ScalarT sa2_dot    = yp[SA2];
        const ScalarT sb1_dot    = yp[SB1];
        const ScalarT sb2_dot    = yp[SB2];
        const ScalarT s_dot      = yp[S];

        const ScalarT pref   = this->toComponentBase(w[PREF]) * ks_;
        const ScalarT udcref = w[UDCREF];
        const ScalarT vref1  = w[VREF1];
        const ScalarT vref2  = w[VREF2];
        const ScalarT qref1  = this->toComponentBase(w[QREF1]);
        const ScalarT qref2  = this->toComponentBase(w[QREF2]) * ks_;
        const ScalarT qpref1 = w[QPREF1];
        const ScalarT qpref2 = w[QPREF2];
        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];

        const ScalarT cd1 = std::cos(delta1);
        const ScalarT sd1 = std::sin(delta1);
        const ScalarT ec1 = voltage(vr1, vi1);
        const ScalarT vd1 = vr1 * cd1 + vi1 * sd1;
        const ScalarT vq1 = vi1 * cd1 - vr1 * sd1;
        const ScalarT cd2 = std::cos(delta2);
        const ScalarT sd2 = std::sin(delta2);
        const ScalarT ec2 = voltage(vr2, vi2);
        const ScalarT vd2 = vr2 * cd2 + vi2 * sd2;
        const ScalarT vq2 = vi2 * cd2 - vr2 * sd2;

        const ScalarT on  = online(s);
        const ScalarT um  = s_c_ * uc + kmid_ * (u1 + u2);
        const ScalarT i1  = s_l_ * il1 + gl_ * (u1 - um);
        const ScalarT i2  = s_l_ * il2 + gl_ * (um - u2);
        const ScalarT ych = KVdc2CH_ * (Vdc2CHon_ - u2);
        const ScalarT ich = chopperCurrent(u2, xch, xfb, on);

        const ScalarT ea1   = vref1 - vs1;
        const ScalarT eb1   = vref1 - vm1;
        const ScalarT pa1   = Math::sigmoid(ka1_ * ea1 * ea1 - ONE<RealT>);
        const ScalarT pb1   = Math::sigmoid(kb1_ * eb1 * eb1 - ONE<RealT>);
        const ScalarT z1    = reactiveInput(eb1 - Kdroop1_ * xv1, qpref1, s_v1_, s_f1_, dbVac1_, zmin1_, zmax1_);
        const ScalarT qset1 = reactiveSetpoint(qref1, z1, pm1, s_f1_, Qac1min_, Qac1max_);
        const ScalarT qcmd1 = qr1 + s_v1_ * xv1;

        const ScalarT ea2   = vref2 - vs2;
        const ScalarT eb2   = vref2 - vm2;
        const ScalarT pa2   = Math::sigmoid(ka2_ * ea2 * ea2 - ONE<RealT>);
        const ScalarT pb2   = Math::sigmoid(kb2_ * eb2 * eb2 - ONE<RealT>);
        const ScalarT z2    = reactiveInput(eb2 - Kdroop2_ * xv2, qpref2, s_v2_, s_f2_, dbVac2_, zmin2_, zmax2_);
        const ScalarT qset2 = reactiveSetpoint(qref2, z2, pm2, s_f2_, Qac2min_, Qac2max_);
        const ScalarT qcmd2 = qr2 + s_v2_ * xv2;

        const ScalarT yq1 = xq1 + s_p_ * qcmd1 / (VOLTAGE_MINIMUM + hinge(vl1 - VOLTAGE_MINIMUM)) + kpw_ * ea1;
        const ScalarT yq2 = xq2 + qcmd2 / (VOLTAGE_MINIMUM + hinge(vl2 - VOLTAGE_MINIMUM));
        const ScalarT ys1 = s_p_ * voltageSupport(ea1, Kvac1dyn_, dbVac1dyn_, Iq1max_) + kfw_ * ea1;
        const ScalarT ys2 = voltageSupport(ea2, Kvac2dyn_, dbVac2dyn_, Iq2max_);
        const ScalarT iq1 = reactiveCurrent(yq1, ys1, ic1_, iq1max_);
        const ScalarT iq2 = reactiveCurrent(yq2, ys2, Iq2ctrlmax_, Iq2max_);

        const ScalarT eu   = voltageError(u1, u2, udcref);
        const ScalarT yu   = voltageOrder(eu, xd, ifilt);
        const ScalarT ypo  = xp + pr / (VOLTAGE_MINIMUM + hinge(vl2 - VOLTAGE_MINIMUM));
        const ScalarT idr1 = limit(yu, -idmax1, idmax1);
        const ScalarT idr2 = limit(s_i_ * yu + s_p_ * ypo, idmin2, idmax2);
        const ScalarT k1   = s_p_ * on * currentScale(idr1, iq1, s_n1_, imax1_);
        const ScalarT k2   = on * currentScale(idr2, iq2, s_n2_, imax2_);

        const ScalarT ecw  = converterVoltage(xx, ex);
        const ScalarT der  = ecw * er0_ - vr1;
        const ScalarT dei  = ecw * ei0_ - vi1;
        const ScalarT irw  = on * (gs_ * der - bs_ * dei);
        const ScalarT iiw  = on * (bs_ * der + gs_ * dei);
        const ScalarT ida1 = k1 * idr1 + irw * cd1 + iiw * sd1;
        const ScalarT iqa1 = k1 * iq1 + irw * sd1 - iiw * cd1;
        const ScalarT ida2 = k2 * idr2;
        const ScalarT iqa2 = k2 * iq2;
        const ScalarT p1   = vd1 * ida1 - vq1 * iqa1;
        const ScalarT q1   = vq1 * ida1 + vd1 * iqa1;
        const ScalarT p2   = vd2 * ida2 - vq2 * iqa2;
        const ScalarT q2   = vq2 * ida2 + vd2 * iqa2;

        const ScalarT id1 = converterCurrent(u1, p1, loss1, on);
        const ScalarT id2 = converterCurrent(u2, ratio2_ * p2, loss2, on);
        const ScalarT yv2 = currentTable(vt2, Id2maxY1AC_, vtab2_, mtab2_);

        f[U1]     = -u1_dot + wc1_ * (id1 - i1);
        f[U2]     = -u2_dot + wc2_ * (id2 + i2 - kch_ * ich);
        f[UC]     = -uc_dot + wc_ * (i1 - i2);
        f[IL1]    = -il1_dot + wl_ * (u1 - um - HALF<RealT> * rline_ * il1);
        f[IL2]    = -il2_dot + wl_ * (um - u2 - HALF<RealT> * rline_ * il2);
        f[ECH]    = -ech_dot + kech_ * u2 * ich;
        f[XFB]    = -xfb_dot + (KIdc2CH_ * ich - xfb) / TIdc2CH_;
        f[XCH]    = -xch_dot + s_i_ * integrator(ych / TVdc2CH_, xch, ZERO<RealT>, Idc2CHmax_);
        f[DELTA1] = -delta1_dot + kdelta_ * std::atan(vq1 / (std::sqrt(ec1 * ec1 + CURRENT_KNEE) + vd1));
        f[DELTA2] = -delta2_dot + kdelta_ * std::atan(vq2 / (std::sqrt(ec2 * ec2 + CURRENT_KNEE) + vd2));
        f[XV1]    = -xv1_dot + s_v1_ * Math::sigmoid(HALF<RealT> - sb1) * integrator(Kiu1_ * z1, xv1, Qac1min_ - qref1, Qac1max_ - qref1);
        f[XV2]    = -xv2_dot + s_v2_ * Math::sigmoid(HALF<RealT> - sb2) * integrator(Kiu2_ * z2, xv2, Qac2min_ - qref2, Qac2max_ - qref2);
        f[QR1]    = -qr1_dot + limit((qset1 - qr1) / tr1_, rqmin1_, rqmax1_);
        f[QR2]    = -qr2_dot + limit((qset2 - qr2) / tr2_, rqmin2_, rqmax2_);
        f[VM1]    = -vm1_dot + (ec1 - vm1) / TVac1_;
        f[VM2]    = -vm2_dot + (ec2 - vm2) / TVac2_;
        f[PM1]    = -pm1_dot + (p1 - pm1) / TP1_;
        f[PM2]    = -pm2_dot + (p2 - pm2) / TP2_;
        f[XD]     = -xd_dot + integrator(kiu_ * eu, xd, -didmax_, didmax_);
        f[IFILT]  = -ifilt_dot + (s_p_ * ida1 + s_i_ * ida2 - ifilt) / tf_;
        f[XQ1]    = -xq1_dot + Math::sigmoid(HALF<RealT> - s_p_ * sa1) * integrator(kqi1_ * (qcmd1 - q1) + kiw_ * ea1, xq1, -diq1_, diq1_);
        f[XQ2]    = -xq2_dot + Math::sigmoid(HALF<RealT> - sa2) * integrator((qcmd2 - q2) / Tuq2_, xq2, -DIq2ctrlmax_, DIq2ctrlmax_);
        f[VL1]    = -vl1_dot + (ec1 - vl1) / Tvf1long_;
        f[VL2]    = -vl2_dot + (ec2 - vl2) / Tvf2long_;
        f[VS1]    = -vs1_dot + (ec1 - vs1) / te1_;
        f[VS2]    = -vs2_dot + (ec2 - vs2) / Tvac2f2_;
        f[VT1]    = -vt1_dot + (ec1 - vt1) / Tvac1f1_;
        f[VT2]    = -vt2_dot + (ec2 - vt2) / Tvac2f1_;
        f[IDMAX1] = -idmax1_dot + limit((currentTable(vt1, Id1maxY1AC_, vtab1_, mtab1_) - idmax1) / RATE_TIME, Id1refratedown_, Id1refrateup_);
        f[IDMAX2] = -idmax2_dot + limit((upperCurrent(yv2, u2) - idmax2) / RATE_TIME, Id2refratedown_, Id2refrateup_);
        f[EX]     = -ex_dot + s_i_ * integrator(KiIac1w_ * xx, ex, Vc1minw_, Vc1maxw_);
        f[XX]     = -xx_dot + s_i_ * (iq1 - iqa1 - xx) / TIq1fw_;
        f[IDMIN2] = -idmin2_dot + limit((lowerCurrent(yv2, u2) - idmin2) / RATE_TIME, -Id2refrateup_, -Id2refratedown_);
        f[XP]     = -xp_dot + s_p_ * Math::sigmoid(HALF<RealT> - sa2) * integrator((pr - p2) / Tpac2_, xp, -DId2ctrlmax_, DId2ctrlmax_);
        f[PR]     = -pr_dot + limit((pref - pr) / RATE_TIME, Pac2refratedown_, Pac2refrateup_);
        f[SA1]    = -sa1_dot + freeze(pa1, sa1, ra1_);
        f[SA2]    = -sa2_dot + freeze(pa2, sa2, ra2_);
        f[SB1]    = -sb1_dot + freeze(pb1, sb1, rb1_);
        f[SB2]    = -sb2_dot + freeze(pb2, sb2, rb2_);
        f[S]      = -s_dot + Math::sigmoid(ech / ECHmax_ - ONE<RealT>) * (ONE<RealT> - s) / LATCH_TIME<RealT>;
        f[LOSS1]  = -loss1 + converterLoss(id1, a1_, b1_, c1_);
        f[LOSS2]  = -loss2 + converterLoss(id2, a2_, b2_, c2_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdca1<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT u1     = y[U1];
        const ScalarT u2     = y[U2];
        const ScalarT delta1 = y[DELTA1];
        const ScalarT delta2 = y[DELTA2];
        const ScalarT xv1    = y[XV1];
        const ScalarT xv2    = y[XV2];
        const ScalarT qr1    = y[QR1];
        const ScalarT qr2    = y[QR2];
        const ScalarT xd     = y[XD];
        const ScalarT ifilt  = y[IFILT];
        const ScalarT xq1    = y[XQ1];
        const ScalarT xq2    = y[XQ2];
        const ScalarT vl1    = y[VL1];
        const ScalarT vl2    = y[VL2];
        const ScalarT vs1    = y[VS1];
        const ScalarT vs2    = y[VS2];
        const ScalarT idmax1 = y[IDMAX1];
        const ScalarT idmax2 = y[IDMAX2];
        const ScalarT ex     = y[EX];
        const ScalarT xx     = y[XX];
        const ScalarT idmin2 = y[IDMIN2];
        const ScalarT xp     = y[XP];
        const ScalarT pr     = y[PR];
        const ScalarT s      = y[S];

        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT udcref = w[UDCREF];
        const ScalarT vref1  = w[VREF1];
        const ScalarT vref2  = w[VREF2];

        const ScalarT cd1   = std::cos(delta1);
        const ScalarT sd1   = std::sin(delta1);
        const ScalarT cd2   = std::cos(delta2);
        const ScalarT sd2   = std::sin(delta2);
        const ScalarT on    = online(s);
        const ScalarT ea1   = vref1 - vs1;
        const ScalarT ea2   = vref2 - vs2;
        const ScalarT qcmd1 = qr1 + s_v1_ * xv1;
        const ScalarT qcmd2 = qr2 + s_v2_ * xv2;

        const ScalarT yq1 = xq1 + s_p_ * qcmd1 / (VOLTAGE_MINIMUM + hinge(vl1 - VOLTAGE_MINIMUM)) + kpw_ * ea1;
        const ScalarT yq2 = xq2 + qcmd2 / (VOLTAGE_MINIMUM + hinge(vl2 - VOLTAGE_MINIMUM));
        const ScalarT ys1 = s_p_ * voltageSupport(ea1, Kvac1dyn_, dbVac1dyn_, Iq1max_) + kfw_ * ea1;
        const ScalarT ys2 = voltageSupport(ea2, Kvac2dyn_, dbVac2dyn_, Iq2max_);
        const ScalarT iq1 = reactiveCurrent(yq1, ys1, ic1_, iq1max_);
        const ScalarT iq2 = reactiveCurrent(yq2, ys2, Iq2ctrlmax_, Iq2max_);

        const ScalarT eu   = voltageError(u1, u2, udcref);
        const ScalarT yu   = voltageOrder(eu, xd, ifilt);
        const ScalarT ypo  = xp + pr / (VOLTAGE_MINIMUM + hinge(vl2 - VOLTAGE_MINIMUM));
        const ScalarT idr1 = limit(yu, -idmax1, idmax1);
        const ScalarT idr2 = limit(s_i_ * yu + s_p_ * ypo, idmin2, idmax2);
        const ScalarT k1   = s_p_ * on * currentScale(idr1, iq1, s_n1_, imax1_);
        const ScalarT k2   = on * currentScale(idr2, iq2, s_n2_, imax2_);

        const ScalarT ecw  = converterVoltage(xx, ex);
        const ScalarT der  = ecw * er0_ - vr1;
        const ScalarT dei  = ecw * ei0_ - vi1;
        const ScalarT irw  = on * (gs_ * der - bs_ * dei);
        const ScalarT iiw  = on * (bs_ * der + gs_ * dei);
        const ScalarT ida1 = k1 * idr1 + irw * cd1 + iiw * sd1;
        const ScalarT iqa1 = k1 * iq1 + irw * sd1 - iiw * cd1;
        const ScalarT ida2 = k2 * idr2;
        const ScalarT iqa2 = k2 * iq2;

        h[IR1] = this->toSystemBase(ida1 * cd1 + iqa1 * sd1);
        h[II1] = this->toSystemBase(ida1 * sd1 - iqa1 * cd1);
        h[IR2] = this->toSystemBase(ida2 * cd2 + iqa2 * sd2) / ks_;
        h[II2] = this->toSystemBase(ida2 * sd2 - iqa2 * cd2) / ks_;

        return 0;
      }

      //
      //  Private methods
      //

      /// Voltage magnitude of a bus
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::voltage(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// DC current out of a converter, zero at zero voltage
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::converterCurrent(ScalarT u, ScalarT p, ScalarT loss, ScalarT on) const
      {
        const ScalarT usq = u * u;

        return -(u * usq / (usq * usq + VOLTAGE_FLOOR4)) * (p + on * loss);
      }

      /// One until the line trips
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::online(ScalarT s) const
      {
        return Math::sigmoid(HALF<RealT> - s);
      }

      /// Chopper current in per unit of its nominal current
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::chopperCurrent(ScalarT u2, ScalarT xch, ScalarT xfb, ScalarT on) const
      {
        return s_i_ * on * limit(KVdc2CH_ * (Vdc2CHon_ - u2) + xch + xfb, ZERO<RealT>, Idc2CHmax_);
      }

      /// Loss of a converter
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::converterLoss(ScalarT id, RealT a, RealT b, RealT c) const
      {
        return c + hinge(a - c + b * std::sqrt(id * id + CURRENT_KNEE));
      }

      /// Active current limit at the filtered voltage
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::currentTable(ScalarT vt, RealT first, const std::array<RealT, 6>& v, const std::array<RealT, 6>& m) const
      {
        const ScalarT lower = m[0] * Math::ramp(vt - v[0]) + m[1] * Math::ramp(vt - v[1]) + m[2] * Math::ramp(vt - v[2]);
        const ScalarT upper = m[3] * Math::ramp(vt - v[3]) + m[4] * Math::ramp(vt - v[4]) + m[5] * Math::ramp(vt - v[5]);

        return first + lower + upper;
      }

      /// Upper active current limit of side 2
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::upperCurrent(ScalarT yv2, ScalarT u2) const
      {
        const ScalarT yu = Id2maxY1DC_ + Math::linseg(u2, Vdc2X1max_, Vdc2X2max_, Id2maxY2DC_ - Id2maxY1DC_);

        return yv2 - s_p_ * Math::ramp(yv2 - yu);
      }

      /// Lower active current limit of side 2
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::lowerCurrent(ScalarT yv2, ScalarT u2) const
      {
        const ScalarT yu = Id2minY1DC_ + Math::linseg(u2, Vdc2X1min_, Vdc2X2min_, Id2minY2DC_ - Id2minY1DC_);

        return -yv2 + s_p_ * Math::ramp(yv2 + yu);
      }

      /// Limited voltage error or power-factor reference
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::reactiveInput(ScalarT ev, ScalarT rho, RealT s_v, RealT s_f, RealT db, RealT zmin, RealT zmax) const
      {
        return limit(s_v * Math::deadband2(ev, -db, db) + s_f * rho, zmin, zmax);
      }

      /// Limited reactive power reference on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::reactiveSetpoint(ScalarT qref, ScalarT z, ScalarT pm, RealT s_f, RealT qmin, RealT qmax) const
      {
        return limit((ONE<RealT> - s_f) * qref + s_f * z * std::sqrt(pm * pm + CURRENT_KNEE), qmin, qmax);
      }

      /// Positive part of `x` in the half-angle form of its square root
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::hinge(ScalarT x) const
      {
        return HALF<RealT> * HINGE_KNEE / std::tan(HALF<RealT> * std::atan2(ScalarT{HINGE_KNEE}, x));
      }

      /// Limit a value between two bounds
      template <typename scalar_type, typename index_type>
      template <typename LowerT, typename UpperT>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::limit(ScalarT x, LowerT lower, UpperT upper) const
      {
        return upper - hinge(upper - lower - hinge(x - lower));
      }

      /// Reactive current of the voltage support
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::voltageSupport(ScalarT ea, RealT gain, RealT db, RealT iq) const
      {
        return limit(gain * Math::deadband2(ea, -db, db), -iq, iq);
      }

      /// Reactive current reference
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::reactiveCurrent(ScalarT order, ScalarT support, RealT ic, RealT iq) const
      {
        return limit(limit(order, -ic, ic) + support, -iq, iq);
      }

      /// DC voltage error of the side in voltage control
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::voltageError(ScalarT u1, ScalarT u2, ScalarT udcref) const
      {
        return s_p_ * u1 + s_i_ * u2 - udcref / Vdcrated_;
      }

      /// Active current order of the DC voltage control
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::voltageOrder(ScalarT eu, ScalarT xd, ScalarT ifilt) const
      {
        return ifilt + limit(kpu_ * eu + xd, -didmax_, didmax_) + kfu_ * Math::deadband2(eu, -dbu_, dbu_);
      }

      /// Scale of the current at its magnitude limit
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::currentScale(ScalarT id, ScalarT iq, RealT s_n, RealT imax) const
      {
        return ONE<RealT> - s_n + s_n * imax / std::sqrt(imax * imax + hinge(id * id + iq * iq - imax * imax));
      }

      /// Voltage of converter 1 that forms the island
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::converterVoltage(ScalarT xx, ScalarT ex) const
      {
        return limit(KpIac1w_ * xx + ex, Vc1minw_, Vc1maxw_);
      }

      /// Derivative of a limited integrator
      template <typename scalar_type, typename index_type>
      template <typename LowerT, typename UpperT>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::integrator(ScalarT rate, ScalarT x, LowerT lower, UpperT upper) const
      {
        const RealT kwind = ONE<RealT> / TIME_CONSTANT_MINIMUM<RealT>;

        return limit(rate, kwind * (lower - x), kwind * (upper - x));
      }

      /// Derivative of a freeze logic with the threshold signal `p`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdca1<scalar_type, index_type>::freeze(ScalarT p, ScalarT s, RealT rate) const
      {
        return p * (ONE<RealT> - s) / LATCH_TIME<RealT> - rate * (ONE<RealT> - p) * s;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Vhvdca1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vhvdca1");
        const Model::ParameterReader    reader(data, "Vhvdca1");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir1_    = initial_values.requireReal(InitialValue::ir1);
          ii1_    = initial_values.requireReal(InitialValue::ii1);
          ir2_    = initial_values.requireReal(InitialValue::ir2);
          ii2_    = initial_values.requireReal(InitialValue::ii2);
          udcref_ = initial_values.requireReal(InitialValue::udcref);
        }
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vref1_  = initial_values.readReal(InitialValue::vref1).value_or(vref1_);
        vref2_  = initial_values.readReal(InitialValue::vref2).value_or(vref2_);
        qref1_  = initial_values.readReal(InitialValue::qref1).value_or(qref1_);
        qref2_  = initial_values.readReal(InitialValue::qref2).value_or(qref2_);
        qpref1_ = initial_values.readReal(InitialValue::qpref1).value_or(qpref1_);
        qpref2_ = initial_values.readReal(InitialValue::qpref2).value_or(qpref2_);

        Rdc_             = reader.readNonNegative(Params::Rdc).value_or(Rdc_);
        ACMVABase1_      = reader.readReal(Params::ACMVABase1).value_or(ACMVABase1_);
        Aloss1_          = reader.readNonNegative(Params::Aloss1).value_or(Aloss1_);
        Bloss1_          = reader.readNonNegative(Params::Bloss1).value_or(Bloss1_);
        Pminloss1_       = reader.readNonNegative(Params::Pminloss1).value_or(Pminloss1_);
        ACMVABase2_      = reader.readReal(Params::ACMVABase2).value_or(ACMVABase2_);
        Aloss2_          = reader.readNonNegative(Params::Aloss2).value_or(Aloss2_);
        Bloss2_          = reader.readNonNegative(Params::Bloss2).value_or(Bloss2_);
        Pminloss2_       = reader.readNonNegative(Params::Pminloss2).value_or(Pminloss2_);
        OpMode_          = reader.readBool(Params::OpMode).value_or(OpMode_);
        Qmode1Flag_      = reader.readInteger(Params::Qmode1Flag).value_or(Qmode1Flag_);
        Qmode2Flag_      = reader.readInteger(Params::Qmode2Flag).value_or(Qmode2Flag_);
        TPLLsync_        = reader.readNonNegative(Params::TPLLsync).value_or(TPLLsync_);
        R1a_             = reader.readNonNegative(Params::R1a).value_or(R1a_);
        X1a_             = reader.readNonNegative(Params::X1a).value_or(X1a_);
        Vdcrated_        = reader.readReal(Params::Vdcrated).value_or(Vdcrated_);
        Ldc_             = reader.readNonNegative(Params::Ldc).value_or(Ldc_);
        Cdc_             = reader.readNonNegative(Params::Cdc).value_or(Cdc_);
        C1_              = reader.readReal(Params::C1).value_or(C1_);
        C2_              = reader.readReal(Params::C2).value_or(C2_);
        Tvac1f2_         = reader.readNonNegative(Params::Tvac1f2).value_or(Tvac1f2_);
        TId1f_           = reader.readNonNegative(Params::TId1f).value_or(TId1f_);
        Tvf1long_        = reader.readNonNegative(Params::Tvf1long).value_or(Tvf1long_);
        Tuq1_            = reader.readNonNegative(Params::Tuq1).value_or(Tuq1_);
        DIq1ctrlmax_     = reader.readReal(Params::DIq1ctrlmax).value_or(DIq1ctrlmax_);
        Iq1ctrlmax_      = reader.readReal(Params::Iq1ctrlmax).value_or(Iq1ctrlmax_);
        Iq1max_          = reader.readReal(Params::Iq1max).value_or(Iq1max_);
        Kvac1dyn_        = reader.readNonNegative(Params::Kvac1dyn).value_or(Kvac1dyn_);
        dbVac1dyn_       = reader.readNonNegative(Params::dbVac1dyn).value_or(dbVac1dyn_);
        dVac1th1_        = reader.readReal(Params::dVac1th1).value_or(dVac1th1_);
        Tdrop11_         = reader.readNonNegative(Params::Tdrop11).value_or(Tdrop11_);
        dbVdc1_          = reader.readNonNegative(Params::dbVdc1).value_or(dbVdc1_);
        KVdc1dyn_        = reader.readNonNegative(Params::KVdc1dyn).value_or(KVdc1dyn_);
        KpVdc1_          = reader.readNonNegative(Params::KpVdc1).value_or(KpVdc1_);
        KiVdc1_          = reader.readNonNegative(Params::KiVdc1).value_or(KiVdc1_);
        DId1ctrlmax_     = reader.readReal(Params::DId1ctrlmax).value_or(DId1ctrlmax_);
        Id1refrateup_    = reader.readReal(Params::Id1refrateup).value_or(Id1refrateup_);
        Id1refratedown_  = reader.readReal(Params::Id1refratedown).value_or(Id1refratedown_);
        TVac1_           = reader.readNonNegative(Params::TVac1).value_or(TVac1_);
        TP1_             = reader.readNonNegative(Params::TP1).value_or(TP1_);
        Tpf1order_       = reader.readNonNegative(Params::Tpf1order).value_or(Tpf1order_);
        dbVac1_          = reader.readNonNegative(Params::dbVac1).value_or(dbVac1_);
        DVac1max_        = reader.readReal(Params::DVac1max).value_or(DVac1max_);
        Kiu1_            = reader.readNonNegative(Params::Kiu1).value_or(Kiu1_);
        Kdroop1_         = reader.readNonNegative(Params::Kdroop1).value_or(Kdroop1_);
        dVac1th2_        = reader.readReal(Params::dVac1th2).value_or(dVac1th2_);
        Tdrop12_         = reader.readNonNegative(Params::Tdrop12).value_or(Tdrop12_);
        pf1min_          = reader.readReal(Params::pf1min).value_or(pf1min_);
        pf1max_          = reader.readReal(Params::pf1max).value_or(pf1max_);
        Qac1max_         = reader.readReal(Params::Qac1max).value_or(Qac1max_);
        Qac1min_         = reader.readReal(Params::Qac1min).value_or(Qac1min_);
        Qac1refrateup_   = reader.readReal(Params::Qac1refrateup).value_or(Qac1refrateup_);
        Qac1refratedown_ = reader.readReal(Params::Qac1refratedown).value_or(Qac1refratedown_);
        Ic1max_          = reader.readReal(Params::Ic1max).value_or(Ic1max_);
        Tvac1f1_         = reader.readNonNegative(Params::Tvac1f1).value_or(Tvac1f1_);
        Vac1X1_          = reader.readReal(Params::Vac1X1).value_or(Vac1X1_);
        Id1maxY1AC_      = reader.readReal(Params::Id1maxY1AC).value_or(Id1maxY1AC_);
        Vac1X2_          = reader.readReal(Params::Vac1X2).value_or(Vac1X2_);
        Id1maxY2AC_      = reader.readReal(Params::Id1maxY2AC).value_or(Id1maxY2AC_);
        Vac1X3_          = reader.readReal(Params::Vac1X3).value_or(Vac1X3_);
        Id1maxY3AC_      = reader.readReal(Params::Id1maxY3AC).value_or(Id1maxY3AC_);
        Vac1X4_          = reader.readReal(Params::Vac1X4).value_or(Vac1X4_);
        Id1maxY4AC_      = reader.readReal(Params::Id1maxY4AC).value_or(Id1maxY4AC_);
        Vac1X5_          = reader.readReal(Params::Vac1X5).value_or(Vac1X5_);
        Id1maxY5AC_      = reader.readReal(Params::Id1maxY5AC).value_or(Id1maxY5AC_);
        Vac1X6_          = reader.readReal(Params::Vac1X6).value_or(Vac1X6_);
        Id1maxY6AC_      = reader.readReal(Params::Id1maxY6AC).value_or(Id1maxY6AC_);
        TVac1f3_         = reader.readNonNegative(Params::TVac1f3).value_or(TVac1f3_);
        KpVac1w_         = reader.readNonNegative(Params::KpVac1w).value_or(KpVac1w_);
        KiVac1w_         = reader.readNonNegative(Params::KiVac1w).value_or(KiVac1w_);
        Iq1ctrlmaxw_     = reader.readReal(Params::Iq1ctrlmaxw).value_or(Iq1ctrlmaxw_);
        KVac1fw_         = reader.readNonNegative(Params::KVac1fw).value_or(KVac1fw_);
        Iq1maxw_         = reader.readReal(Params::Iq1maxw).value_or(Iq1maxw_);
        TIq1fw_          = reader.readNonNegative(Params::TIq1fw).value_or(TIq1fw_);
        KpIac1w_         = reader.readNonNegative(Params::KpIac1w).value_or(KpIac1w_);
        KiIac1w_         = reader.readReal(Params::KiIac1w).value_or(KiIac1w_);
        Vc1minw_         = reader.readReal(Params::Vc1minw).value_or(Vc1minw_);
        Vc1maxw_         = reader.readReal(Params::Vc1maxw).value_or(Vc1maxw_);
        Vdc2CHon_        = reader.readReal(Params::Vdc2CHon).value_or(Vdc2CHon_);
        KVdc2CH_         = reader.readReal(Params::KVdc2CH).value_or(KVdc2CH_);
        TVdc2CH_         = reader.readNonNegative(Params::TVdc2CH).value_or(TVdc2CH_);
        Idc2CHmax_       = reader.readReal(Params::Idc2CHmax).value_or(Idc2CHmax_);
        KIdc2CH_         = reader.readReal(Params::KIdc2CH).value_or(KIdc2CH_);
        TIdc2CH_         = reader.readNonNegative(Params::TIdc2CH).value_or(TIdc2CH_);
        InomCH_          = reader.readReal(Params::InomCH).value_or(InomCH_);
        ECHmax_          = reader.readReal(Params::ECHmax).value_or(ECHmax_);
        Tvac2f2_         = reader.readNonNegative(Params::Tvac2f2).value_or(Tvac2f2_);
        TId2f_           = reader.readNonNegative(Params::TId2f).value_or(TId2f_);
        Tvf2long_        = reader.readNonNegative(Params::Tvf2long).value_or(Tvf2long_);
        Tuq2_            = reader.readNonNegative(Params::Tuq2).value_or(Tuq2_);
        DIq2ctrlmax_     = reader.readReal(Params::DIq2ctrlmax).value_or(DIq2ctrlmax_);
        Iq2ctrlmax_      = reader.readReal(Params::Iq2ctrlmax).value_or(Iq2ctrlmax_);
        Iq2max_          = reader.readReal(Params::Iq2max).value_or(Iq2max_);
        Kvac2dyn_        = reader.readNonNegative(Params::Kvac2dyn).value_or(Kvac2dyn_);
        dbVac2dyn_       = reader.readNonNegative(Params::dbVac2dyn).value_or(dbVac2dyn_);
        dVac2th1_        = reader.readReal(Params::dVac2th1).value_or(dVac2th1_);
        Tdrop21_         = reader.readNonNegative(Params::Tdrop21).value_or(Tdrop21_);
        dbVdc2_          = reader.readNonNegative(Params::dbVdc2).value_or(dbVdc2_);
        KVdc2dyn_        = reader.readNonNegative(Params::KVdc2dyn).value_or(KVdc2dyn_);
        KpVdc2_          = reader.readNonNegative(Params::KpVdc2).value_or(KpVdc2_);
        KiVdc2_          = reader.readNonNegative(Params::KiVdc2).value_or(KiVdc2_);
        DId2ctrlmax_     = reader.readReal(Params::DId2ctrlmax).value_or(DId2ctrlmax_);
        Id2refrateup_    = reader.readReal(Params::Id2refrateup).value_or(Id2refrateup_);
        Id2refratedown_  = reader.readReal(Params::Id2refratedown).value_or(Id2refratedown_);
        Tpac2_           = reader.readNonNegative(Params::Tpac2).value_or(Tpac2_);
        Pac2refrateup_   = reader.readReal(Params::Pac2refrateup).value_or(Pac2refrateup_);
        Pac2refratedown_ = reader.readReal(Params::Pac2refratedown).value_or(Pac2refratedown_);
        TVac2_           = reader.readNonNegative(Params::TVac2).value_or(TVac2_);
        TP2_             = reader.readNonNegative(Params::TP2).value_or(TP2_);
        Tpf2order_       = reader.readNonNegative(Params::Tpf2order).value_or(Tpf2order_);
        dbVac2_          = reader.readNonNegative(Params::dbVac2).value_or(dbVac2_);
        DVac2max_        = reader.readReal(Params::DVac2max).value_or(DVac2max_);
        Kiu2_            = reader.readNonNegative(Params::Kiu2).value_or(Kiu2_);
        Kdroop2_         = reader.readNonNegative(Params::Kdroop2).value_or(Kdroop2_);
        dVac2th2_        = reader.readReal(Params::dVac2th2).value_or(dVac2th2_);
        Tdrop22_         = reader.readNonNegative(Params::Tdrop22).value_or(Tdrop22_);
        pf2min_          = reader.readReal(Params::pf2min).value_or(pf2min_);
        pf2max_          = reader.readReal(Params::pf2max).value_or(pf2max_);
        Qac2max_         = reader.readReal(Params::Qac2max).value_or(Qac2max_);
        Qac2min_         = reader.readReal(Params::Qac2min).value_or(Qac2min_);
        Qac2refrateup_   = reader.readReal(Params::Qac2refrateup).value_or(Qac2refrateup_);
        Qac2refratedown_ = reader.readReal(Params::Qac2refratedown).value_or(Qac2refratedown_);
        Ic2max_          = reader.readReal(Params::Ic2max).value_or(Ic2max_);
        Tvac2f1_         = reader.readNonNegative(Params::Tvac2f1).value_or(Tvac2f1_);
        Vac2X1_          = reader.readReal(Params::Vac2X1).value_or(Vac2X1_);
        Id2maxY1AC_      = reader.readReal(Params::Id2maxY1AC).value_or(Id2maxY1AC_);
        Vac2X2_          = reader.readReal(Params::Vac2X2).value_or(Vac2X2_);
        Id2maxY2AC_      = reader.readReal(Params::Id2maxY2AC).value_or(Id2maxY2AC_);
        Vac2X3_          = reader.readReal(Params::Vac2X3).value_or(Vac2X3_);
        Id2maxY3AC_      = reader.readReal(Params::Id2maxY3AC).value_or(Id2maxY3AC_);
        Vac2X4_          = reader.readReal(Params::Vac2X4).value_or(Vac2X4_);
        Id2maxY4AC_      = reader.readReal(Params::Id2maxY4AC).value_or(Id2maxY4AC_);
        Vac2X5_          = reader.readReal(Params::Vac2X5).value_or(Vac2X5_);
        Id2maxY5AC_      = reader.readReal(Params::Id2maxY5AC).value_or(Id2maxY5AC_);
        Vac2X6_          = reader.readReal(Params::Vac2X6).value_or(Vac2X6_);
        Id2maxY6AC_      = reader.readReal(Params::Id2maxY6AC).value_or(Id2maxY6AC_);
        Vdc2X1min_       = reader.readReal(Params::Vdc2X1min).value_or(Vdc2X1min_);
        Id2minY1DC_      = reader.readReal(Params::Id2minY1DC).value_or(Id2minY1DC_);
        Vdc2X2min_       = reader.readReal(Params::Vdc2X2min).value_or(Vdc2X2min_);
        Id2minY2DC_      = reader.readReal(Params::Id2minY2DC).value_or(Id2minY2DC_);
        Vdc2X1max_       = reader.readReal(Params::Vdc2X1max).value_or(Vdc2X1max_);
        Id2maxY1DC_      = reader.readReal(Params::Id2maxY1DC).value_or(Id2maxY1DC_);
        Vdc2X2max_       = reader.readReal(Params::Vdc2X2max).value_or(Vdc2X2max_);
        Id2maxY2DC_      = reader.readReal(Params::Id2maxY2DC).value_or(Id2maxY2DC_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vhvdca1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::p1, [this]
                      { return w_.getData()[VR1] * h_.getData()[IR1] + w_.getData()[VI1] * h_.getData()[II1]; });
        monitor_->set(Variable::q1, [this]
                      { return w_.getData()[VI1] * h_.getData()[IR1] - w_.getData()[VR1] * h_.getData()[II1]; });
        monitor_->set(Variable::p2, [this]
                      { return w_.getData()[VR2] * h_.getData()[IR2] + w_.getData()[VI2] * h_.getData()[II2]; });
        monitor_->set(Variable::q2, [this]
                      { return w_.getData()[VI2] * h_.getData()[IR2] - w_.getData()[VR2] * h_.getData()[II2]; });
        monitor_->set(Variable::udc1, [this]
                      { return y_.getData()[U1] * Vdcrated_; });
        monitor_->set(Variable::udc2, [this]
                      { return y_.getData()[U2] * Vdcrated_; });
        monitor_->set(Variable::idc1, [this]
                      { return converterCurrent(y_.getData()[U1], this->toComponentBase(w_.getData()[VR1] * h_.getData()[IR1] + w_.getData()[VI1] * h_.getData()[II1]), y_.getData()[LOSS1], online(y_.getData()[S])) * ibase_; });
        monitor_->set(Variable::idc2, [this]
                      { return converterCurrent(y_.getData()[U2], this->toComponentBase(w_.getData()[VR2] * h_.getData()[IR2] + w_.getData()[VI2] * h_.getData()[II2]), y_.getData()[LOSS2], online(y_.getData()[S])) * ibase_; });
        monitor_->set(Variable::ich, [this]
                      { return chopperCurrent(y_.getData()[U2], y_.getData()[XCH], y_.getData()[XFB], online(y_.getData()[S])) * InomCH_; });
        monitor_->set(Variable::ech, [this]
                      { return y_.getData()[ECH]; });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vhvdca1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VHVDCA1_MANIFEST>({&TPLLsync_, &Tvac1f2_, &TId1f_, &Tvf1long_, &Tuq1_, &Tdrop11_, &TVac1_, &TP1_, &Tpf1order_, &Tdrop12_, &Tvac1f1_, &TVac1f3_, &TIq1fw_, &TVdc2CH_, &TIdc2CH_, &Tvac2f2_, &TId2f_, &Tvf2long_, &Tuq2_, &Tdrop21_, &Tpac2_, &TVac2_, &TP2_, &Tpf2order_, &Tdrop22_, &Tvac2f1_});

        this->setComponentBase(ACMVABase1_ * static_cast<RealT>(1.0e6));
        ks_     = ACMVABase1_ / ACMVABase2_;
        ratio2_ = ACMVABase2_ / ACMVABase1_;

        s_i_  = static_cast<RealT>(OpMode_);
        s_p_  = ONE<RealT> - s_i_;
        s_l_  = static_cast<RealT>(Ldc_ > ZERO<RealT>);
        s_c_  = static_cast<RealT>(Cdc_ > ZERO<RealT>);
        s_v1_ = s_p_ * static_cast<RealT>(Qmode1Flag_ == 1);
        s_v2_ = static_cast<RealT>(Qmode2Flag_ == 1);
        s_f1_ = static_cast<RealT>(Qmode1Flag_ == 2);
        s_f2_ = static_cast<RealT>(Qmode2Flag_ == 2);
        s_n1_ = static_cast<RealT>(Ic1max_ > ZERO<RealT>);
        s_n2_ = static_cast<RealT>(Ic2max_ > ZERO<RealT>);

        const RealT milli = static_cast<RealT>(1.0e-3);
        const RealT kilo  = static_cast<RealT>(1.0e3);
        const RealT mega  = static_cast<RealT>(1.0e6);
        ibase_            = ACMVABase1_ / Vdcrated_;
        rline_            = Rdc_ * ibase_ / Vdcrated_;
        if (Ldc_ > ZERO<RealT>)
        {
          wl_ = TWO<RealT> * kilo * Vdcrated_ / (Ldc_ * ibase_);
        }
        else
        {
          gl_ = TWO<RealT> / rline_;
        }
        if (Cdc_ > ZERO<RealT>)
        {
          wc_ = mega * ibase_ / (Cdc_ * Vdcrated_);
        }
        kmid_ = HALF<RealT> * (ONE<RealT> - s_c_);
        wc1_  = mega * ibase_ / (C1_ * Vdcrated_);
        wc2_  = mega * ibase_ / (C2_ * Vdcrated_);
        a1_   = milli * Aloss1_ / ACMVABase1_;
        a2_   = milli * Aloss2_ / ACMVABase1_;
        b1_   = Bloss1_ / Vdcrated_;
        b2_   = Bloss2_ / Vdcrated_;
        c1_   = milli * Pminloss1_ / ACMVABase1_;
        c2_   = milli * Pminloss2_ / ACMVABase1_;
        kch_  = InomCH_ / ibase_;
        kech_ = Vdcrated_ * InomCH_;

        kdelta_ = TWO<RealT> / TPLLsync_;
        ka1_    = ONE<RealT> / (dVac1th1_ * dVac1th1_);
        ka2_    = ONE<RealT> / (dVac2th1_ * dVac2th1_);
        kb1_    = ONE<RealT> / (dVac1th2_ * dVac1th2_);
        kb2_    = ONE<RealT> / (dVac2th2_ * dVac2th2_);
        ra1_    = std::numbers::ln2_v<RealT> / Tdrop11_;
        ra2_    = std::numbers::ln2_v<RealT> / Tdrop21_;
        rb1_    = std::numbers::ln2_v<RealT> / Tdrop12_;
        rb2_    = std::numbers::ln2_v<RealT> / Tdrop22_;

        const auto ratio = [](RealT pf)
        { return std::sqrt(ONE<RealT> - pf * pf) / pf; };
        zmin1_  = -DVac1max_;
        zmax1_  = DVac1max_;
        tr1_    = RATE_TIME;
        rqmin1_ = Qac1refratedown_;
        rqmax1_ = Qac1refrateup_;
        if (Qmode1Flag_ == 2)
        {
          zmin1_  = -ratio(pf1min_);
          zmax1_  = ratio(pf1max_);
          tr1_    = Tpf1order_;
          rqmin1_ = -RATE_UNLIMITED;
          rqmax1_ = RATE_UNLIMITED;
        }
        zmin2_  = -DVac2max_;
        zmax2_  = DVac2max_;
        tr2_    = RATE_TIME;
        rqmin2_ = Qac2refratedown_;
        rqmax2_ = Qac2refrateup_;
        if (Qmode2Flag_ == 2)
        {
          zmin2_  = -ratio(pf2min_);
          zmax2_  = ratio(pf2max_);
          tr2_    = Tpf2order_;
          rqmin2_ = -RATE_UNLIMITED;
          rqmax2_ = RATE_UNLIMITED;
        }

        const auto select = [this](RealT interconnected, RealT islanded)
        { return s_p_ * interconnected + s_i_ * islanded; };
        te1_    = select(Tvac1f2_, TVac1f3_);
        ic1_    = select(Iq1ctrlmax_, Iq1ctrlmaxw_);
        diq1_   = select(DIq1ctrlmax_, Iq1ctrlmaxw_);
        iq1max_ = select(Iq1max_, Iq1maxw_);
        kqi1_   = s_p_ / Tuq1_;
        kpw_    = s_i_ * KpVac1w_;
        kiw_    = s_i_ * KiVac1w_;
        kfw_    = s_i_ * KVac1fw_;
        kpu_    = select(KpVdc1_, KpVdc2_);
        kiu_    = select(KiVdc1_, KiVdc2_);
        kfu_    = select(KVdc1dyn_, KVdc2dyn_);
        dbu_    = select(dbVdc1_, dbVdc2_);
        didmax_ = select(DId1ctrlmax_, DId2ctrlmax_);
        tf_     = select(TId1f_, TId2f_);
        imax1_  = s_n1_ * Ic1max_ + ONE<RealT> - s_n1_;
        imax2_  = s_n2_ * Ic2max_ + ONE<RealT> - s_n2_;
        gs_     = s_i_ * R1a_ / (R1a_ * R1a_ + X1a_ * X1a_);
        bs_     = -s_i_ * X1a_ / (R1a_ * R1a_ + X1a_ * X1a_);

        const auto changes = [](const std::array<RealT, 6>& x, const std::array<RealT, 6>& y)
        {
          std::array<RealT, 6> m{};
          for (size_t j = 1; j < x.size(); ++j)
          {
            const RealT slope  = (y[j] - y[j - 1]) / (x[j] - x[j - 1]);
            m[j - 1]          += slope;
            m[j]              -= slope;
          }
          return m;
        };
        vtab1_ = {Vac1X1_, Vac1X2_, Vac1X3_, Vac1X4_, Vac1X5_, Vac1X6_};
        vtab2_ = {Vac2X1_, Vac2X2_, Vac2X3_, Vac2X4_, Vac2X5_, Vac2X6_};
        mtab1_ = changes(vtab1_, {Id1maxY1AC_, Id1maxY2AC_, Id1maxY3AC_, Id1maxY4AC_, Id1maxY5AC_, Id1maxY6AC_});
        mtab2_ = changes(vtab2_, {Id2maxY1AC_, Id2maxY2AC_, Id2maxY3AC_, Id2maxY4AC_, Id2maxY5AC_, Id2maxY6AC_});
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
