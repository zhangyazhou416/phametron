#pragma once

// The Phametron real-number type.
//
// Pulsar timing lives or dies by precision: F1 ~ -1e-15 Hz against F0 ~ 100 Hz
// means phase accumulations must be carried in more than double precision.
// TEMPO2 uses `long double` everywhere for the same reason.
//
// All of Phametron refers to this alias, never to `long double` directly, so a
// future __float128 backend (TEMPO2 has one under TEMPO2_ENABLE_FLOAT128) is a
// one-line change plus a constants audit. Keep literals `L`-suffixed everywhere.

namespace phametron {

using long_double = long double;

} // namespace phametron
