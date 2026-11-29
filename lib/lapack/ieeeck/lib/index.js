

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import ieeeck from './ieeeck.js';
import strided from './strided.js';


// MAIN //

setReadOnly( ieeeck, 'strided', strided );


// EXPORTS //

export default /** @type {typeof ieeeck & { strided: typeof strided }} */ ( ieeeck );
export { strided };
