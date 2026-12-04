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
import zsycon3 from './zsycon_3.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zsycon3, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zsycon3 & { strided: typeof strided }} */ ( zsycon3 );
export { strided };
