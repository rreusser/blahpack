

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import iparmq from './iparmq.js';
import strided from './strided.js';


// MAIN //

setReadOnly( iparmq, 'strided', strided );


// EXPORTS //

export default /** @type {typeof iparmq & { strided: typeof strided }} */ ( iparmq );
export { strided };
