

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import ilaenv from './ilaenv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ilaenv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ilaenv & { strided: typeof strided }} */ ( ilaenv );
export { strided };
