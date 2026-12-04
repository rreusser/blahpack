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
import dlaqr0 from './dlaqr0.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlaqr0, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlaqr0 & { strided: typeof strided }} */ ( dlaqr0 );
export { strided };
