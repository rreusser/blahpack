// target: lib/util.js
// lib/util.js is where `copysign` lives.
function copysign( a, b ) {
	const m = Math.abs( a );
	return ( b < 0.0 || ( b === 0.0 && 1.0 / b < 0.0 ) ) ? -m : m;
}

export default copysign;
