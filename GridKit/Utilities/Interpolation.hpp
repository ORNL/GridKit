#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace GridKit
{
  namespace Utilities
  {
    /// One-dimensional interpolation and smoothing on a strictly increasing grid.
    class Interpolation
    {
    public:
      enum class Method
      {
        LINEAR,
        PCHIP,
        SPLINE
      };

      static Interpolation linear(std::span<const double> x, std::span<const double> y)
      {
        return {x, y, Method::LINEAR};
      }

      static Interpolation pchip(std::span<const double> x, std::span<const double> y)
      {
        return {x, y, Method::PCHIP};
      }

      static Interpolation spline(std::span<const double> x, std::span<const double> y, double lambda = 0)
      {
        return {x, y, Method::SPLINE, lambda};
      }

      Interpolation(std::span<const double> x, std::span<const double> y, Method method = Method::PCHIP, std::optional<double> lambda = std::nullopt)
        : knots_(x.begin(), x.end())
      {
        if (x.size() < 2 || x.size() != y.size())
        {
          throw std::invalid_argument("Expected at least two (x, y) pairs");
        }
        if (lambda && (method != Method::SPLINE || !std::isfinite(*lambda) || *lambda < 0))
        {
          throw std::invalid_argument("Only spline accepts a finite nonnegative lambda");
        }

        const auto          n = x.size() - 1;
        std::vector<double> h(n), slope(n);
        for (std::size_t i = 0; i < n; ++i)
        {
          h[i] = x[i + 1] - x[i];
          if (!std::isfinite(h[i]) || h[i] <= 0)
          {
            throw std::invalid_argument("Interpolation points must be finite and strictly increasing");
          }
          slope[i] = (y[i + 1] - y[i]) / h[i];
          if (!std::isfinite(slope[i]))
          {
            throw std::invalid_argument("Nonfinite sample value or slope");
          }
        }

        coefficients_.resize(n);
        last_ = y.back();
        if (method == Method::LINEAR || n == 1)
        {
          for (std::size_t i = 0; i < n; ++i)
          {
            coefficients_[i] = {y[i], slope[i], 0, 0};
          }
        }
        else if (method == Method::PCHIP)
        {
          fitPchip(h, slope, y);
        }
        else
        {
          fitSpline(h, slope, {y.begin(), y.end()}, lambda.value_or(0));
        }
        for (const auto& [a, b, c, d] : coefficients_)
        {
          if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d))
          {
            throw std::invalid_argument("Nonfinite polynomial coefficients");
          }
        }
      }

      /// Hold the endpoint values outside the sampled time range.
      double operator()(double x) const
      {
        if (x <= knots_.front())
        {
          return coefficients_.front().a;
        }
        if (x >= knots_.back())
        {
          return last_;
        }
        const auto right         = std::upper_bound(knots_.begin() + 1, knots_.end() - 1, x);
        const auto i             = static_cast<std::size_t>(right - knots_.begin() - 1);
        const auto& [a, b, c, d] = coefficients_[i];
        const double dx          = x - knots_[i];
        return a + dx * (b + dx * (c + dx * d));
      }

    private:
      struct Coefficients
      {
        double a, b, c, d;
      };

      /// Shape-preserving cubic Hermite interpolation on nonuniform intervals.
      void fitPchip(const std::vector<double>& h, const std::vector<double>& slope, std::span<const double> y)
      {
        const auto endpoint = [](double h1, double h2, double s1, double s2)
        {
          const double m = ((2 * h1 + h2) * s1 - h1 * s2) / (h1 + h2);
          if (s1 == 0 || std::signbit(m) != std::signbit(s1))
          {
            return 0.0;
          }
          return std::abs(m) > 3 * std::abs(s1) ? 3 * s1 : m;
        };

        const auto          n = h.size();
        std::vector<double> m(n + 1, 0);
        m.front() = endpoint(h[0], h[1], slope[0], slope[1]);
        m.back()  = endpoint(h[n - 1], h[n - 2], slope[n - 1], slope[n - 2]);
        for (std::size_t i = 1; i < n; ++i)
        {
          const double left  = slope[i - 1];
          const double right = slope[i];
          if (left != 0 && right != 0 && std::signbit(left) == std::signbit(right))
          {
            const double w1 = 2 * h[i] + h[i - 1];
            const double w2 = h[i] + 2 * h[i - 1];
            m[i]            = (w1 + w2) / (w1 / left + w2 / right);
          }
        }
        for (std::size_t i = 0; i < n; ++i)
        {
          coefficients_[i] = {y[i], m[i], (3 * slope[i] - 2 * m[i] - m[i + 1]) / h[i], (m[i] + m[i + 1] - 2 * slope[i]) / (h[i] * h[i])};
        }
      }

      /// Natural cubic spline minimizing sum (y - f)^2 + lambda integral (f'')^2.
      void fitSpline(const std::vector<double>& h, const std::vector<double>& slope, std::vector<double> y, double lambda)
      {
        // Solve (R + lambda Q^T Q) m = Q^T y for the interior second derivatives.
        // Q^T takes differences of adjacent slopes. R is the tridiagonal
        // natural spline matrix. Store just the three bands of the Cholesky factor.
        const auto          n = h.size();
        std::vector<double> diag(n), lower(n), second(n), m(n + 1, 0);
        for (std::size_t i = 1; i < n; ++i)
        {
          const double l = 1 / h[i - 1];
          const double r = 1 / h[i];
          double       a = (h[i - 1] + h[i]) / 3 + lambda * (l * l + (l + r) * (l + r) + r * r);
          double       b = slope[i] - slope[i - 1];
          if (i > 2)
          {
            second[i]  = lambda * l / h[i - 2] / diag[i - 2];
            a         -= second[i] * second[i];
            b         -= second[i] * m[i - 2];
          }
          if (i > 1)
          {
            const double off  = h[i - 1] / 6 - lambda * l * (1 / h[i - 2] + 2 * l + r);
            lower[i]          = (off - second[i] * lower[i - 1]) / diag[i - 1];
            a                -= lower[i] * lower[i];
            b                -= lower[i] * m[i - 1];
          }
          if (!std::isfinite(a) || a <= 0)
          {
            throw std::invalid_argument("Ill-conditioned cubic spline fit");
          }
          diag[i] = std::sqrt(a);
          m[i]    = b / diag[i];
        }
        for (std::size_t i = n - 1; i > 0; --i)
        {
          m[i]     /= diag[i];
          m[i - 1] -= lower[i] * m[i];
          if (i > 2)
          {
            m[i - 2] -= second[i] * m[i];
          }
        }

        // Recover fitted samples y - lambda Q m. At lambda = 0 the spline interpolates.
        for (std::size_t i = 0; i < n; ++i)
        {
          const double correction  = lambda * (m[i + 1] - m[i]) / h[i];
          y[i]                    -= correction;
          y[i + 1]                += correction;
        }
        last_ = y.back();
        for (std::size_t i = 0; i < n; ++i)
        {
          const double b   = (y[i + 1] - y[i]) / h[i] - h[i] * (2 * m[i] + m[i + 1]) / 6;
          coefficients_[i] = {y[i], b, m[i] / 2, (m[i + 1] - m[i]) / (6 * h[i])};
        }
      }

      std::vector<double>       knots_;
      std::vector<Coefficients> coefficients_;
      double                    last_;
    };
  } // namespace Utilities
} // namespace GridKit
