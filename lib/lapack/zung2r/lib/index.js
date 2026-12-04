/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zung2r from './zung2r.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zung2r, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zung2r & { strided: typeof strided }} */ ( zung2r );
export { strided };
