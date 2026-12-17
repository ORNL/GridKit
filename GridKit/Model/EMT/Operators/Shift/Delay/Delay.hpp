/**
 * @file Delay.hpp
 * @brief Accepted history of a vector signal with a transport delay.
 */

#pragma once

#include <algorithm>
#include <complex>
#include <deque>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// One transport delay shared by all entries of a vector.
    template <typename RealT, typename IdxT>
    class Delay
    {
    public:
      struct Sample
      {
        RealT value;
        RealT slope;
      };

      explicit Delay(RealT tau)
        : tau_(tau)
      {
      }

      RealT nextArrival() const
      {
        return arrivals_.empty() ? std::numeric_limits<RealT>::infinity() : arrivals_.front().time;
      }

      bool applyArrival(RealT t)
      {
        bool jump = false;
        right_    = t;
        while (nextArrival() <= t + roundoff(t))
        {
          jump |= arrivals_.front().jump;
          arrivals_.pop_front();
        }
        return jump;
      }

      /// The steady-state input supplies the entire history up to the initial time.
      InitialValue<RealT> initialize(const InitialValue<RealT>& u)
      {
        u_     = u;
        first_ = count_ = 0;
        arrivals_.clear();
        right_           = -std::numeric_limits<RealT>::infinity();
        auto&      a     = append(ZERO<RealT>);
        auto       y     = u;
        const auto shift = std::polar(ONE<RealT>, -u.omega * tau_);
        for (IdxT k = 0; k < u.values.size(); ++k)
        {
          a.x[k]       = {u.values[k].real(), -u.omega * u.values[k].imag()};
          y.values[k] *= shift;
        }
        return y;
      }

      /// Keep the bracket of the oldest possible lookup. Reuse its storage as time advances.
      template <typename Source>
      void accept(RealT t, bool restart, Source source)
      {
        if (!count_ || (restart ? t != at(count_ - 1).t : t <= at(count_ - 1).t))
        {
          throw std::logic_error("Delay: invalid history time");
        }
        while (count_ > 1 && at(1).t + tau_ < t - roundoff(t))
        {
          first_ = (first_ + 1) % knots_.size();
          --count_;
        }
        // Once a step has reached the rising or falling flank, the local
        // error test already sees the excursion. Keep regular steps there.
        while (!arrivals_.empty() && !arrivals_.front().jump && arrivals_.front().start <= t)
        {
          arrivals_.pop_front();
        }
        auto& b       = append(t);
        auto& a       = at(count_ - 2);
        b.corner      = restart;
        bool jump     = false;
        bool extremum = false;
        for (IdxT k = 0; k < u_.values.size(); ++k)
        {
          auto& x          = a.x[k];
          auto& y          = b.x[k];
          y                = source(k);
          const auto scale = std::max({ONE<RealT>, std::abs(x.value), std::abs(y.value)});
          if (restart)
          {
            jump |= std::abs(y.value - x.value) > INITIAL_STATE_TOLERANCE<RealT> * scale;
          }
          else if (a.corner)
          {
            // A consistent restart need not supply derivatives of algebraic values.
            x.slope = TWO<RealT> * (y.value - x.value) / (t - a.t) - y.slope;
          }
          else if (count_ >= 4 && at(count_ - 4).t + tau_ > t + roundoff(t))
          {
            // A pulse can rise and fall inside one later step. Target its
            // turning point so the error test sees the excursion.
            const RealT before  = x.value - at(count_ - 3).x[k].value;
            const RealT after   = y.value - x.value;
            extremum           |= ((before > 0 && after <= 0) || (before < 0 && after >= 0))
                        && std::max(std::abs(before), std::abs(after)) > INITIAL_STATE_TOLERANCE<RealT> * scale;
          }
        }
        if (jump || extremum)
        {
          arrivals_.push_back({(jump ? t : a.t) + tau_, jump, jump ? t : at(count_ - 4).t + tau_});
        }
      }

      /// Write the known part of u(t - tau) and return the coefficient of the trial value u(t).
      RealT read(RealT t, std::span<RealT> known) const
      {
        // Assembly requests the Jacobian before the initial state is available.
        if (count_ == 0)
        {
          std::ranges::fill(known, ZERO<RealT>);
          return ZERO<RealT>;
        }
        const RealT eps = roundoff(t);
        if (t < tau_ - eps)
        {
          const auto shift = std::polar(ONE<RealT>, u_.omega * (t - tau_));
          for (IdxT k = 0; k < known.size(); ++k)
          {
            known[k] = (u_.values[k] * shift).real();
          }
          return ZERO<RealT>;
        }

        const auto& last = at(count_ - 1);
        if (t > last.t + tau_ + eps)
        {
          // Complete the polynomial with the Newton iterate, without using an algebraic trial derivative.
          const auto h      = t - last.t;
          const auto r      = ONE<RealT> - tau_ / h;
          const auto weight = last.corner ? r : r * r;
          for (IdxT k = 0; k < known.size(); ++k)
          {
            known[k] = (ONE<RealT> - weight) * last.x[k].value + h * (r - weight) * last.x[k].slope;
          }
          return weight;
        }

        // Paths with the same travel time can differ by roundoff. Take the left
        // limit of the whole group until the solver applies the arrivals.
        const bool right = t <= right_ + eps;
        IdxT       lo = 0, hi = count_;
        while (lo < hi)
        {
          const IdxT  mid     = lo + (hi - lo) / 2;
          const RealT arrival = at(mid).t + tau_;
          if (right ? arrival <= t + eps : arrival < t - eps)
          {
            lo = mid + 1;
          }
          else
          {
            hi = mid;
          }
        }

        const IdxT knot = right && lo ? lo - 1 : lo;
        if (knot < count_ && std::abs(at(knot).t + tau_ - t) <= eps)
        {
          const auto& x = at(knot).x;
          for (IdxT k = 0; k < known.size(); ++k)
          {
            known[k] = x[k].value;
          }
          return ZERO<RealT>;
        }

        if (lo == 0 || lo == count_)
        {
          throw std::logic_error("Delay: time outside retained history");
        }
        const auto& a = at(lo - 1);
        const auto& b = at(lo);
        const RealT h = b.t - a.t;
        const RealT r = std::clamp((t - a.t - tau_) / h, ZERO<RealT>, ONE<RealT>);
        for (IdxT k = 0; k < known.size(); ++k)
        {
          const auto  x = a.x[k], y = b.x[k];
          const RealT d = y.value - x.value;
          const RealT p = h * x.slope;
          if (h > tau_)
          {
            // Use the same polynomial that the accepted step solved.
            known[k] = x.value + (a.corner ? r * d : r * (p + r * (d - p)));
          }
          else
          {
            const RealT q = 3 * d - 2 * p - h * y.slope, s = p + h * y.slope - 2 * d;
            known[k] = x.value + r * (p + r * (q + r * s));
          }
        }
        return ZERO<RealT>;
      }

    private:
      static RealT roundoff(RealT t)
      {
        return 100 * std::numeric_limits<RealT>::epsilon() * std::abs(t);
      }

      struct Arrival
      {
        RealT time;
        bool  jump;
        RealT start;
      };

      struct Knot
      {
        RealT               t;
        bool                corner;
        std::vector<Sample> x;
      };

      const Knot& at(IdxT i) const
      {
        return knots_[(first_ + i) % knots_.size()];
      }

      Knot& at(IdxT i)
      {
        return knots_[(first_ + i) % knots_.size()];
      }

      Knot& append(RealT t)
      {
        if (count_ == knots_.size())
        {
          std::rotate(knots_.begin(), knots_.begin() + static_cast<std::ptrdiff_t>(first_), knots_.end());
          first_ = 0;
          knots_.resize(2 * count_ + 1);
        }
        auto& a  = at(count_++);
        a.t      = t;
        a.corner = false;
        a.x.resize(u_.values.size());
        return a;
      }

      RealT               tau_;
      InitialValue<RealT> u_;
      std::vector<Knot>   knots_;
      std::deque<Arrival> arrivals_;
      IdxT                first_{0}, count_{0};
      RealT               right_{};
    };
  } // namespace EMT
} // namespace GridKit
