// target: lib/lapack/zlaic1/lib/base.js
// The reference writes SESTPR = TMP*SQRT( S1*S1+S2*S2 ) and
// C = SQRT( DZNRM2(...)**2 + DZNRM2(...)**2 ): real operands, not the parts
// of one complex value, so the squared form is a faithful translation.
function faithful( tmp, s1, s2, n1, n2 ) {
	return [ tmp * Math.sqrt( ( s1 * s1 ) + ( s2 * s2 ) ), Math.sqrt( ( n1 * n1 ) + ( n2 * n2 ) ) ];
}

export default faithful;
