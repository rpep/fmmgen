//############################################
//#
//# Functions for running the Barnes-Hut
//# method for gravitational source particles.
//#
//# (C) Ryan Pepper, 2018
//# University of Southampton, UK
//#
//#
//###########################################
#pragma once
#include "tree.hpp"
#include "utils.hpp"
#include <iostream>
#include<omp.h>

template <int D>
void M_sanity_check(const std::vector<Cell<D>> &cells);

template <int D>
void evaluate_P2M(std::vector<Cell<D>> &cells,
                  const double *bx, const double *by, const double *bz,
                  const double *bS, size_t ncrit, size_t exporder);

template <int D>
void evaluate_M2M(std::vector<Cell<D>> &cells,
                  const std::vector<std::vector<size_t>> &levels, size_t exporder);


template <int D>
void evaluate_L2L(std::vector<Cell<D>> &cells, const std::vector<std::vector<size_t>> &levels,
                  size_t exporder);

template <int D>
void evaluate_L2P(std::vector<Cell<D>> &cells,
                  const double *tx, const double *ty, const double *tz,
                  double *F, size_t ncrit, size_t exporder);

//! Targets are at (tx, ty, tz). If they are `separate` points, sources exactly at one do not act on it;
//! if not they are the sources themselves, and each leaves out itself.
template <int D>
void evaluate_direct(const double *tx, const double *ty, const double *tz, size_t nt, bool separate,
                     const double *bx, const double *by, const double *bz,
                     const double *bS, double *F, size_t n);


/*! \brief All pairs of cells that interact, by M2L or P2P, sorted by target.

    Those with target A are [group[A], group[A + 1]) of a list. evaluate_M2L_lazy and evaluate_P2P_lazy give a thread
    all of the entries of a target, which is why they need no atomics. */
template <int D>
void find_interactions(const std::vector<Cell<D>> &cells, double theta,
                       std::vector<Interaction> &M2L_list, std::vector<size_t> &M2L_group,
                       std::vector<Interaction> &P2P_list, std::vector<size_t> &P2P_group);




template <int D>
void evaluate_M2L_lazy(std::vector<Cell<D>> &cells,
                    std::vector<Interaction> &M2L_list,
                    std::vector<size_t> &M2L_group, size_t order);

template <int D>
void evaluate_P2P_lazy(std::vector<Cell<D>> &cells,
                    const double *tx, const double *ty, const double *tz, bool separate,
                    const double *bx, const double *by, const double *bz,
                    const double *body_S, const SourceKinds &kinds,
                    std::vector<Interaction> &P2P_list,
                    std::vector<size_t> &P2P_group, double *F);

template <int D>
void evaluate_M2P_and_P2P(const double *tx, const double *ty, const double *tz, bool separate,
  const double *bx, const double *by, const double *bz,
  const double *bS, const SourceKinds &kinds, unsigned int p, size_t m,
  std::vector<Cell<D>> &cells, double *F, unsigned int n_crit, double theta,
  unsigned int exporder);
