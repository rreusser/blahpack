/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dsyr2k from './dsyr2k.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsyr2k, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsyr2k & { strided: typeof strided }} */ ( dsyr2k );
export { strided };
