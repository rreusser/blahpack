/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import idamax from './idamax.js';
import strided from './strided.js';


// MAIN //

setReadOnly( idamax, 'strided', strided );


// EXPORTS //

export default /** @type {typeof idamax & { strided: typeof strided }} */ ( idamax );
export { strided };
