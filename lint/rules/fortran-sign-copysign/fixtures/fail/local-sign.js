// target: lib/lapack/dlasv2/lib/base.js
// expect: localSign
function sign( a, b ) {
	const mag = Math.abs( a );
	if ( b > 0.0 || ( b === 0.0 && !Object.is( b, -0.0 ) ) ) {
		return mag;
	}
	return -mag;
}

export default sign;
