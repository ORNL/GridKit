/**
 * @file VectorFitImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT VectorFit operator.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>
#include <vector>

#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Set the input, output and pole state dimensions.
     *
     * The first nonempty matrix in `D`, `E`, `residues` determines the
     * number of outputs (rows) and inputs (columns).
     *
     * @param[in] data Coefficients, poles and residues.
     * @param[in] scale Factor of the transfer function, such as a length.
     *
     * @throws std::bad_alloc if the parameters cannot be allocated.
     */
    template <typename real_type, typename index_type>
    VectorFit<real_type, index_type>::VectorFit(const ModelDataT& data, RealT scale)
    {
      initializeParameters(data);
      // Scale the output coefficients once. The poles and memory states are unchanged.
      if (scale != ONE<RealT>)
      {
        for (RealVectorT* values : {&D_, &E_, &Ar_, &Ac_, &Bc_})
        {
          auto* entries = values->getData();
          for (IdxT entry = 0; entry < values->getSize(); ++entry)
          {
            entries[entry] *= scale;
          }
          values->setDataUpdated();
        }
      }
      v_offset_ = num_inputs_ * (num_real_poles_ + num_conjugate_pairs_);
    }

    /**
     * @brief Memory states and output for a constant or sinusoidal input.
     *
     * At a zero pole at DC the caller checks the zero input through the memory residual.
     *
     * @param[in] u Input.
     * @param[out] states Memory states, `w` then `v`.
     * @param[out] y Output.
     * @param[in] integrals At DC, one constant per input for each zero pole.
     * @return 0 on success, negative for invalid or missing values or resonance.
     */
    template <typename real_type, typename index_type>
    int VectorFit<real_type, index_type>::initialize(
        const InitialValue<RealT>& u,
        InitialValue<RealT>&       states,
        InitialValue<RealT>&       y,
        const InitialValue<RealT>& integrals) const
    {
      using Log = ::GridKit::Utilities::Logger;

      if (u.values.size() != num_inputs_)
      {
        Log::error() << "EMT::VectorFit: expected " << num_inputs_ << " inputs\n";
        return -1;
      }
      if (integrals.omega != ZERO<RealT>)
      {
        Log::error() << "EMT::VectorFit: initial integrals must be constant\n";
        return -1;
      }

      const auto multiply = [](const Pair<RealT>& a, const Pair<RealT>& b)
      {
        return Pair<RealT>{a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]};
      };

      const RealT  omega = u.omega;
      const RealT* ar    = ar_.getData();
      const RealT* ac    = ac_.getData();
      const RealT* wc    = wc_.getData();

      states.omega = omega;
      states.values.resize(size());
      size_t integral = 0;
      for (IdxT pole = 0; pole < num_real_poles_; ++pole)
      {
        const RealT denominator = ar[pole] * ar[pole] + omega * omega;
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          auto& w = states.values[pole * num_inputs_ + input];
          if (denominator == ZERO<RealT>)
          {
            // At DC, dw/dt = u leaves the integral free. The initial residual requires the input to be zero.
            if (integral == integrals.values.size())
            {
              Log::error() << "EMT::VectorFit: a pole at zero needs its initial integral at DC\n";
              return -1;
            }
            w = integrals.values[integral++];
          }
          else
          {
            // 1 / (j omega - ar)
            w = multiply({-ar[pole] / denominator, -omega / denominator}, u.values[input]);
          }
        }
      }
      if (integral != integrals.values.size())
      {
        Log::error() << "EMT::VectorFit: unexpected initial integral\n";
        return -1;
      }
      for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
      {
        // d = j omega - ac, and w = d u / (d^2 + wc^2), v = wc u / (d^2 + wc^2)
        const Pair<RealT> d{-ac[pair], omega};
        const Pair<RealT> sum{ac[pair] * ac[pair] - omega * omega + wc[pair] * wc[pair], -TWO<RealT> * ac[pair] * omega};
        const RealT       denominator = sum[0] * sum[0] + sum[1] * sum[1];
        if (denominator == ZERO<RealT>)
        {
          Log::error() << "EMT::VectorFit: input frequency coincides with a pole\n";
          return -1;
        }
        const Pair<RealT> inverse{sum[0] / denominator, -sum[1] / denominator};
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real     = (num_real_poles_ + pair) * num_inputs_ + input;
          const IdxT imag     = v_offset_ + pair * num_inputs_ + input;
          const auto response = multiply(inverse, u.values[input]);
          states.values[real] = multiply(d, response);
          states.values[imag] = {wc[pair] * response[0], wc[pair] * response[1]};
        }
      }

      // The coefficients of the output are real, so it maps the real and the imaginary parts separately
      y.omega = omega;
      y.values.assign(num_outputs_, Pair<RealT>{});
      std::vector<RealT> state(size());
      std::vector<RealT> in(num_inputs_);
      std::vector<RealT> rate(num_inputs_);
      for (const size_t part : {size_t{0}, size_t{1}})
      {
        for (IdxT entry = 0; entry < size(); ++entry)
        {
          state[entry] = states.values[entry][part];
        }
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const Pair<RealT> derivative = multiply({ZERO<RealT>, omega}, u.values[input]);
          in[input]                    = u.values[input][part];
          rate[input]                  = derivative[part];
        }
        std::vector<RealT> out(num_outputs_);
        output(state.data(), in.data(), rate.data(), out.data());
        for (IdxT row = 0; row < num_outputs_; ++row)
        {
          y.values[row][part] = out[row];
        }
      }
      return 0;
    }

    /**
     * @brief Check the sizes and shapes of the data and the pairing of
     *        complex poles.
     *
     * @return The failed checks.
     */
    template <typename real_type, typename index_type>
    Model::ConfigurationChecks VectorFit<real_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("VectorFit");
      checks.check(num_outputs_ > 0 && num_inputs_ > 0, "Number of inputs and outputs must be positive");
      checks.check(D_.getSize() == num_outputs_ * num_inputs_, "D must have one row per output and one column per input");
      checks.check(E_.getSize() == num_outputs_ * num_inputs_, "E must have one row per output and one column per input");
      checks.check(residues_shaped_, "Each output-input pair must have one residue per pole");
      checks.check(real_residues_, "Real poles must have real residues");
      checks.check(conjugate_pairs_, "Complex poles and their residues must occur in consecutive conjugate pairs");
      return checks;
    }

    /**
     * @brief Set the tolerance of each memory state to the tolerance of its
     *        input over the pole magnitude.
     *
     * A pole at zero keeps the input tolerance.
     *
     * @param[in] u_tol Tolerance of each input.
     * @param[out] tol Tolerance of each memory state.
     */
    template <typename real_type, typename index_type>
    void VectorFit<real_type, index_type>::setAbsoluteTolerance(const RealT* u_tol, RealT* tol) const
    {
      const auto scale = [](RealT tolerance, RealT magnitude)
      {
        if (magnitude > ZERO<RealT>)
        {
          return tolerance / magnitude;
        }
        return tolerance;
      };

      const RealT* ar = ar_.getData();
      const RealT* ac = ac_.getData();
      const RealT* wc = wc_.getData();
      for (IdxT input = 0; input < num_inputs_; ++input)
      {
        for (IdxT pole = 0; pole < num_real_poles_; ++pole)
        {
          tol[pole * num_inputs_ + input] = scale(u_tol[input], std::abs(ar[pole]));
        }
        for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
        {
          const RealT magnitude                               = std::hypot(ac[pair], wc[pair]);
          tol[(num_real_poles_ + pair) * num_inputs_ + input] = scale(u_tol[input], magnitude);
          tol[v_offset_ + pair * num_inputs_ + input]         = scale(u_tol[input], magnitude);
        }
      }
    }

    /**
     * @brief Write the residuals of the memory states and add the output to `y`.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] w Memory states.
     * @param[in] wp Their derivatives.
     * @param[in] u Input.
     * @param[in] up Its derivative.
     * @param[out] f Residuals of the memory states.
     * @param[in,out] y Entries that the output is added to.
     */
    template <typename real_type, typename index_type>
    template <typename value_type>
    void VectorFit<real_type, index_type>::evaluate(
        const value_type* w,
        const value_type* wp,
        const value_type* u,
        const value_type* up,
        value_type*       f,
        value_type*       y) const
    {
      stateResidual(w, wp, u, f);
      output(w, u, up, y);
    }

    /**
     * @brief Write the residuals of the memory states.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] w Memory states.
     * @param[in] wp Their derivatives.
     * @param[in] u Input.
     * @param[out] f Residuals, at the indices of `w`.
     */
    template <typename real_type, typename index_type>
    template <typename value_type>
    void VectorFit<real_type, index_type>::stateResidual(
        const value_type* w,
        const value_type* wp,
        const value_type* u,
        value_type*       f) const
    {
      const RealT* ar = ar_.getData();
      const RealT* ac = ac_.getData();
      const RealT* wc = wc_.getData();

      for (IdxT pole = 0; pole < num_real_poles_; ++pole)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = pole * num_inputs_ + input;
          f[real]         = -wp[real] + ar[pole] * w[real] + u[input];
        }
      }

      for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = (num_real_poles_ + pair) * num_inputs_ + input;
          const IdxT imag = v_offset_ + pair * num_inputs_ + input;
          f[real]         = -wp[real] + ac[pair] * w[real] - wc[pair] * w[imag] + u[input];
          f[imag]         = -wp[imag] + wc[pair] * w[real] + ac[pair] * w[imag];
        }
      }
    }

    /**
     * @brief Add the output to `y`.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] w Memory states.
     * @param[in] u Input.
     * @param[in] up Its derivative.
     * @param[in,out] y Entries that the output is added to.
     */
    template <typename real_type, typename index_type>
    template <typename value_type>
    void VectorFit<real_type, index_type>::output(
        const value_type* w,
        const value_type* u,
        const value_type* up,
        value_type*       y) const
    {
      const RealT* D           = D_.getData();
      const RealT* E           = E_.getData();
      const RealT* Ar          = Ar_.getData();
      const RealT* Ac          = Ac_.getData();
      const RealT* Bc          = Bc_.getData();
      const IdxT   num_entries = num_outputs_ * num_inputs_;

      for (IdxT row = 0; row < num_outputs_; ++row)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT entry  = row * num_inputs_ + input;
          y[row]           += D[entry] * u[input] + E[entry] * up[input];
          for (IdxT pole = 0; pole < num_real_poles_; ++pole)
          {
            y[row] += Ar[pole * num_entries + entry] * w[pole * num_inputs_ + input];
          }
          for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
          {
            const IdxT real  = (num_real_poles_ + pair) * num_inputs_ + input;
            const IdxT imag  = v_offset_ + pair * num_inputs_ + input;
            y[row]          += TWO<RealT> * (Ac[pair * num_entries + entry] * w[real] - Bc[pair * num_entries + entry] * w[imag]);
          }
        }
      }
    }

    /**
     * @brief Store `matrix` row-major in `values`.
     *
     * @param[in] matrix One row per output and one column per input, or empty.
     * @param[out] values Zero-filled for an omitted matrix, empty for invalid dimensions.
     *
     * @throws std::bad_alloc if the values cannot be allocated.
     *
     * @pre `num_outputs_` and `num_inputs_` are set.
     */
    template <typename real_type, typename index_type>
    void VectorFit<real_type, index_type>::coefficients(const Matrix<RealT>& matrix, RealVectorT& values) const
    {
      const bool shaped = matrix.size() == num_outputs_ && std::ranges::all_of(matrix, [this](const auto& row)
                                                                               { return row.size() == num_inputs_; });

      IdxT size = 0;
      if (matrix.empty() || shaped)
      {
        size = num_outputs_ * num_inputs_;
      }
      if (values.resize(size) != 0 || values.setToZero() != 0)
      {
        ::GridKit::Utilities::Logger::error() << "EMT::VectorFit: failed to allocate the coefficients\n";
        throw std::bad_alloc{};
      }

      if (shaped)
      {
        RealT* entries = values.getData();
        for (IdxT row = 0; row < num_outputs_; ++row)
        {
          std::ranges::copy(matrix[row], entries + row * num_inputs_);
        }
        values.setDataUpdated();
      }
    }

    /**
     * @brief Read the dimensions and the coefficients, and store the real
     *        poles and the first pole of each conjugate pair, with their
     *        residues.
     *
     * @param[in] data Coefficients, poles and residues.
     *
     * @throws std::bad_alloc if the parameters cannot be allocated.
     *
     * @post The flags that `verify` reports are set. Misshaped residues store
     *       no poles.
     */
    template <typename real_type, typename index_type>
    void VectorFit<real_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      const auto shape = [this](const auto& matrix)
      {
        if (num_outputs_ == 0 && !matrix.empty())
        {
          num_outputs_ = static_cast<IdxT>(matrix.size());
          num_inputs_  = static_cast<IdxT>(matrix.front().size());
        }
      };
      shape(data.D);
      shape(data.E);
      shape(data.residues);

      coefficients(data.D, D_);
      coefficients(data.E, E_);

      const auto num_poles   = static_cast<IdxT>(data.poles.size());
      const IdxT num_entries = num_outputs_ * num_inputs_;

      // Residue of entry (row, input) at pole p is at entry * num_poles + p
      std::vector<Pair<RealT>> residues;
      for (const auto& row : data.residues)
      {
        residues_shaped_ = residues_shaped_ && row.size() == num_inputs_;
        for (const auto& entry : row)
        {
          residues_shaped_ = residues_shaped_ && entry.size() == num_poles;
          residues.insert(residues.end(), entry.begin(), entry.end());
        }
      }
      residues_shaped_ = residues_shaped_ && residues.size() == num_entries * num_poles;

      // Exact comparison by intent, of the finite values that the case parser gives
      const auto equal = [](RealT x, RealT y)
      {
        return !(x < y) && !(x > y);
      };

      // Position in the data of each real pole and of the first pole of each conjugate pair
      std::vector<IdxT> real_poles;
      std::vector<IdxT> first_poles;
      IdxT              position = 0;
      while (residues_shaped_ && position < num_poles)
      {
        if (equal(data.poles[position][1], ZERO<RealT>))
        {
          real_poles.push_back(position);
          position += 1;
          continue;
        }
        first_poles.push_back(position);
        position += 2;
      }
      num_real_poles_      = static_cast<IdxT>(real_poles.size());
      num_conjugate_pairs_ = static_cast<IdxT>(first_poles.size());

      if (ar_.resize(num_real_poles_) != 0
          || Ar_.resize(num_real_poles_ * num_entries) != 0
          || ac_.resize(num_conjugate_pairs_) != 0
          || wc_.resize(num_conjugate_pairs_) != 0
          || Ac_.resize(num_conjugate_pairs_ * num_entries) != 0
          || Bc_.resize(num_conjugate_pairs_ * num_entries) != 0)
      {
        ::GridKit::Utilities::Logger::error() << "EMT::VectorFit: failed to allocate the poles and residues\n";
        throw std::bad_alloc{};
      }

      RealT* ar = ar_.getData();
      RealT* Ar = Ar_.getData();
      for (IdxT pole = 0; pole < num_real_poles_; ++pole)
      {
        ar[pole] = data.poles[real_poles[pole]][0];
        for (IdxT entry = 0; entry < num_entries; ++entry)
        {
          const Pair<RealT>& residue     = residues[entry * num_poles + real_poles[pole]];
          Ar[pole * num_entries + entry] = residue[0];
          real_residues_                 = real_residues_ && equal(residue[1], ZERO<RealT>);
        }
      }

      RealT* ac = ac_.getData();
      RealT* wc = wc_.getData();
      RealT* Ac = Ac_.getData();
      RealT* Bc = Bc_.getData();
      for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
      {
        const IdxT  first   = first_poles[pair];
        const IdxT  partner = first + 1;
        const RealT a       = data.poles[first][0];
        const RealT b       = data.poles[first][1];
        bool        paired  = partner < num_poles && equal(data.poles[partner][0], a) && equal(data.poles[partner][1], -b);
        ac[pair]            = a;
        wc[pair]            = b;
        for (IdxT entry = 0; entry < num_entries; ++entry)
        {
          const Pair<RealT>& residue     = residues[entry * num_poles + first];
          Ac[pair * num_entries + entry] = residue[0];
          Bc[pair * num_entries + entry] = residue[1];
          if (paired)
          {
            const Pair<RealT>& conjugate = residues[entry * num_poles + partner];
            paired                       = equal(conjugate[0], residue[0]) && equal(conjugate[1], -residue[1]);
          }
        }
        conjugate_pairs_ = conjugate_pairs_ && paired;
      }
      ar_.setDataUpdated();
      Ar_.setDataUpdated();
      ac_.setDataUpdated();
      wc_.setDataUpdated();
      Ac_.setDataUpdated();
      Bc_.setDataUpdated();
    }
  } // namespace EMT
} // namespace GridKit
