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
import zptcon from './zptcon.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zptcon, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zptcon & { strided: typeof strided }} */ ( zptcon );
export { strided };
