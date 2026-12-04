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
import zgeqr2 from './zgeqr2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgeqr2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgeqr2 & { strided: typeof strided }} */ ( zgeqr2 );
export { strided };
