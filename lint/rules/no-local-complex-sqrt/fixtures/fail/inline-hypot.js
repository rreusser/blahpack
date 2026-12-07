// target: lib/lapack/zhgeqz/lib/base.js
// expect: local
import { hypot } from '../../../util.js';

function rtdisc( negDetR, negDetI ) {
	return Math.sqrt( ( hypot( negDetR, negDetI ) + Math.abs( negDetR ) ) * 0.5 );
}

export default rtdisc;
