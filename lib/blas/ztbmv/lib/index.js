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
import ztbmv from './ztbmv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ztbmv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ztbmv & { strided: typeof strided }} */ ( ztbmv );
export { strided };
