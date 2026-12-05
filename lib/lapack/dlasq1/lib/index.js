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
import dlasq1 from './dlasq1.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlasq1, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlasq1 & { strided: typeof strided }} */ ( dlasq1 );
export { strided };
