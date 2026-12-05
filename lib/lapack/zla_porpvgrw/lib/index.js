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
import zla_porpvgrw from './zla_porpvgrw.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zla_porpvgrw, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zla_porpvgrw & { strided: typeof strided }} */ ( zla_porpvgrw );
export { strided };
