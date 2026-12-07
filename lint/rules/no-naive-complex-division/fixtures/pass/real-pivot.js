// target: lib/lapack/dgttrf/lib/base.js
// Real partial pivoting compares magnitudes and divides once: not a complex division.
function eliminate( d, dl, du, i ) {
	let fact;
	let temp;
	if ( Math.abs( d[ i ] ) >= Math.abs( dl[ i ] ) ) {
		fact = dl[ i ] / d[ i ];
		dl[ i ] = fact;
		d[ i + 1 ] -= fact * du[ i ];
	} else {
		fact = d[ i ] / dl[ i ];
		d[ i ] = dl[ i ];
		dl[ i ] = fact;
		temp = du[ i ];
		du[ i ] = d[ i + 1 ];
		d[ i + 1 ] = temp - ( fact * d[ i + 1 ] );
	}
}

export default eliminate;
