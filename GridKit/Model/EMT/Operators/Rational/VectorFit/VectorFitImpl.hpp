/**
 * @file VectorFitImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT VectorFit operator.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`. Its kernels name the
 * external values and derivatives `u` and `up`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct the operator that the data describes.
     *
     * The output dimension `N` and the input dimension `K` are the rows and
     * columns of the first of `D`, `E` and the residues that the data gives.
     * Layout: internal variables `w` and `v`, input `u` of size `K`, output
     * `y` of size `N`. `verify` reports invalid data.
     *
     * @param[in] data Coefficients, poles and residues.
     */
    template <typename scalar_type, typename index_type>
    VectorFit<scalar_type, index_type>::VectorFit(const ModelDataT& data)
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

      D_ = coefficients(data.D);
      E_ = coefficients(data.E);
      setDerivedParameters(data);

      const auto num_real_poles      = static_cast<IdxT>(ar_.size());
      const auto num_conjugate_pairs = static_cast<IdxT>(ac_.size());
      this->setLayout({num_inputs_ * (num_real_poles + num_conjugate_pairs), num_inputs_ * num_conjugate_pairs}, {}, {num_inputs_}, {num_outputs_});
      w_offset_ = this->offset(VectorFitInternalVariables::w);
      v_offset_ = this->offset(VectorFitInternalVariables::v);
      u_offset_ = this->inputOffset(VectorFitInputs::u);
    }

    /**
     * @brief Check the sizes and shapes of the data and the pairing of
     *        complex poles.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks VectorFit<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("VectorFit");
      checks.check(num_outputs_ > 0 && num_inputs_ > 0, "N and K must be positive");
      checks.check(D_.size() == num_outputs_ * num_inputs_ && E_.size() == num_outputs_ * num_inputs_, "D and E must be N by K");
      checks.check(residues_shaped_, "residues must be N by K by Q");
      checks.check(real_residues_, "real poles must have real residues");
      checks.check(conjugate_pairs_, "complex poles and their residues must come in conjugate pairs");
      return checks;
    }

    /**
     * @brief Set the tolerance of each memory state to the tolerance of its
     *        input over the pole magnitude.
     *
     * The argument is unused. A pole at zero keeps the input tolerance.
     *
     * @return 0.
     *
     * @pre The system has set every tolerance to the relative tolerance, and
     *      the components before this one have set their own.
     */
    template <typename scalar_type, typename index_type>
    int VectorFit<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      const auto scale = [](RealT tolerance, RealT magnitude)
      {
        if (magnitude > ZERO<RealT>)
        {
          return tolerance / magnitude;
        }
        return tolerance;
      };

      const auto w                   = this->absoluteTolerance(VectorFitInternalVariables::w);
      const auto v                   = this->absoluteTolerance(VectorFitInternalVariables::v);
      const auto num_real_poles      = static_cast<IdxT>(ar_.size());
      const auto num_conjugate_pairs = static_cast<IdxT>(ac_.size());
      for (IdxT input = 0; input < num_inputs_; ++input)
      {
        const RealT input_tol = this->externalTolerance(u_offset_ + input);
        for (IdxT pole = 0; pole < num_real_poles; ++pole)
        {
          w[pole * num_inputs_ + input] = scale(input_tol, std::abs(ar_[pole]));
        }
        for (IdxT pair = 0; pair < num_conjugate_pairs; ++pair)
        {
          w[(num_real_poles + pair) * num_inputs_ + input] = scale(input_tol, std::hypot(ac_[pair], wc_[pair]));
          v[pair * num_inputs_ + input]                    = scale(input_tol, std::hypot(ac_[pair], wc_[pair]));
        }
      }
      return 0;
    }

    /**
     * @brief Write the residuals of the memory states `w` and `v`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VectorFit<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* u, const T*, T* f) const
    {
      const auto num_real_poles      = static_cast<IdxT>(ar_.size());
      const auto num_conjugate_pairs = static_cast<IdxT>(ac_.size());

      for (IdxT pole = 0; pole < num_real_poles; ++pole)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = w_offset_ + pole * num_inputs_ + input;
          f[real]         = -yp[real] + ar_[pole] * y[real] + u[u_offset_ + input];
        }
      }

      for (IdxT pair = 0; pair < num_conjugate_pairs; ++pair)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = w_offset_ + (num_real_poles + pair) * num_inputs_ + input;
          const IdxT imag = v_offset_ + pair * num_inputs_ + input;
          f[real]         = -yp[real] + ac_[pair] * y[real] - wc_[pair] * y[imag] + u[u_offset_ + input];
          f[imag]         = -yp[imag] + wc_[pair] * y[real] + ac_[pair] * y[imag];
        }
      }
    }

    /**
     * @brief Write the output `y`.
     *
     * @pre The entries of `y` are zero on entry.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VectorFit<scalar_type, index_type>::output(OutputsT, const T* y, const T*, const T* u, const T* up, T* f) const
    {
      const auto num_real_poles      = static_cast<IdxT>(ar_.size());
      const auto num_conjugate_pairs = static_cast<IdxT>(ac_.size());
      const IdxT num_entries         = num_outputs_ * num_inputs_;

      for (IdxT row = 0; row < num_outputs_; ++row)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT entry  = row * num_inputs_ + input;
          f[row]           += D_[entry] * u[u_offset_ + input] + E_[entry] * up[u_offset_ + input];
          for (IdxT pole = 0; pole < num_real_poles; ++pole)
          {
            f[row] += Ar_[pole * num_entries + entry] * y[w_offset_ + pole * num_inputs_ + input];
          }
          for (IdxT pair = 0; pair < num_conjugate_pairs; ++pair)
          {
            const IdxT real  = w_offset_ + (num_real_poles + pair) * num_inputs_ + input;
            const IdxT imag  = v_offset_ + pair * num_inputs_ + input;
            f[row]          += TWO<RealT> * (Ac_[pair * num_entries + entry] * y[real] - Bc_[pair * num_entries + entry] * y[imag]);
          }
        }
      }
    }

    /**
     * @brief Row-major copy of `matrix`.
     *
     * @param[in] matrix Coefficient of `N` rows and `K` columns, empty if omitted.
     * @return `N * K` values, all zero if `matrix` is empty, or no values if
     *         `matrix` is misshaped.
     *
     * @pre `num_outputs_` and `num_inputs_` are set.
     */
    template <typename scalar_type, typename index_type>
    std::vector<typename VectorFit<scalar_type, index_type>::RealT>
    VectorFit<scalar_type, index_type>::coefficients(const Matrix<RealT>& matrix) const
    {
      std::vector<RealT> values;
      if (matrix.empty())
      {
        values.assign(num_outputs_ * num_inputs_, ZERO<RealT>);
        return values;
      }

      const bool shaped = matrix.size() == num_outputs_ && std::ranges::all_of(matrix, [this](const auto& row)
                                                                               { return row.size() == num_inputs_; });
      if (!shaped)
      {
        return values;
      }

      for (const auto& row : matrix)
      {
        for (const RealT value : row)
        {
          values.push_back(value);
        }
      }
      return values;
    }

    /**
     * @brief Store the real poles and the first pole of each conjugate pair,
     *        with their residues.
     *
     * @param[in] data Poles and residues.
     *
     * @pre `num_outputs_` and `num_inputs_` are set.
     * @post The flags that `verify` reports are set. Misshaped residues store
     *       no poles.
     */
    template <typename scalar_type, typename index_type>
    void VectorFit<scalar_type, index_type>::setDerivedParameters(const ModelDataT& data)
    {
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
      if (!residues_shaped_)
      {
        return;
      }

      // Exact comparison by intent, of the finite values that the case parser gives
      const auto equal = [](RealT x, RealT y)
      {
        return !(x < y) && !(x > y);
      };

      IdxT pole = 0;
      while (pole < num_poles)
      {
        const RealT a = data.poles[pole][0];
        const RealT b = data.poles[pole][1];
        if (equal(b, ZERO<RealT>))
        {
          ar_.push_back(a);
          for (IdxT entry = 0; entry < num_entries; ++entry)
          {
            const Pair<RealT>& residue = residues[entry * num_poles + pole];
            Ar_.push_back(residue[0]);
            real_residues_ = real_residues_ && equal(residue[1], ZERO<RealT>);
          }
          pole += 1;
          continue;
        }

        const IdxT partner = pole + 1;
        bool       paired  = partner < num_poles && equal(data.poles[partner][0], a) && equal(data.poles[partner][1], -b);
        ac_.push_back(a);
        wc_.push_back(b);
        for (IdxT entry = 0; entry < num_entries; ++entry)
        {
          const Pair<RealT>& residue = residues[entry * num_poles + pole];
          Ac_.push_back(residue[0]);
          Bc_.push_back(residue[1]);
          if (paired)
          {
            const Pair<RealT>& conjugate = residues[entry * num_poles + partner];
            paired                       = equal(conjugate[0], residue[0]) && equal(conjugate[1], -residue[1]);
          }
        }
        conjugate_pairs_  = conjugate_pairs_ && paired;
        pole             += 2;
      }
    }
  } // namespace EMT
} // namespace GridKit
