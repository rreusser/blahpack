/**
* Reference-exact mode for Node (ticket 0152, docs/optimization-policy.md).
*
* Translations import lib/mixed.js, which computes mixed real/complex arithmetic componentwise. Preloading this file
* makes Node resolve that one module to lib/mixed-exact.js, gfortran's full complex operation, so every result
* matches the reference bit for bit:
*
*   node --import ./bin/exact-mode.mjs --test lib/lapack/zlasr/test/*.js
*   NODE_OPTIONS="--import $PWD/bin/exact-mode.mjs" node bin/...   (child processes inherit it)
*
* It also gives the callers of each kernel that keeps a considered divergence from the reference's operation order
* (CONVENTIONS X8, ticket 0133: dnrm2, dznrm2, dsyr2k, dtrsm, ztrsm) that kernel's reference translation,
* bench/<k>-opt/variants/v0-reference.js, so a caller's tests can compare with its Fortran fixtures exactly. The
* kernel's own tests keep the shipped kernel (bin/lib/exact-mode-hooks.mjs).
*
* Nothing changes at run time: the substitution happens when the module is resolved.
*/

import { register } from 'node:module';

register( './lib/exact-mode-hooks.mjs', import.meta.url );
