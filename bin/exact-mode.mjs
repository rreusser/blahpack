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
* Nothing changes at run time: the substitution happens when the module is resolved.
*/

import { register } from 'node:module';

register( './lib/exact-mode-hooks.mjs', import.meta.url );
