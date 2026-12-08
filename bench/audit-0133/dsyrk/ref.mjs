// Straight translation of reference DSYRK (BLAS 3.12.1), same signature as lib/blas/dsyrk/lib/base.js.
export default function dsyrk( uplo, trans, N, K, alpha, A, sa1, sa2, oA, beta, C, sc1, sc2, oC ) {
	const up = uplo === 'upper';
	let i, j, l, temp, i0, i1;
	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) return C;
	if ( alpha === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( i = i0; i < i1; i++ ) {
				const p = oC + i*sc1 + j*sc2;
				C[ p ] = ( beta === 0.0 ) ? 0.0 : beta * C[ p ];
			}
		}
		return C;
	}
	if ( trans === 'no-transpose' ) {
		for ( j = 0; j < N; j++ ) {
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			if ( beta === 0.0 ) {
				for ( i = i0; i < i1; i++ ) C[ oC + i*sc1 + j*sc2 ] = 0.0;
			} else if ( beta !== 1.0 ) {
				for ( i = i0; i < i1; i++ ) C[ oC + i*sc1 + j*sc2 ] = beta * C[ oC + i*sc1 + j*sc2 ];
			}
			for ( l = 0; l < K; l++ ) {
				const ajl = A[ oA + j*sa1 + l*sa2 ];
				if ( ajl !== 0.0 ) {
					temp = alpha * ajl;
					for ( i = i0; i < i1; i++ ) {
						const p = oC + i*sc1 + j*sc2;
						C[ p ] = C[ p ] + ( temp * A[ oA + i*sa1 + l*sa2 ] );
					}
				}
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( i = i0; i < i1; i++ ) {
				temp = 0.0;
				for ( l = 0; l < K; l++ ) temp = temp + ( A[ oA + l*sa1 + i*sa2 ] * A[ oA + l*sa1 + j*sa2 ] );
				const p = oC + i*sc1 + j*sc2;
				C[ p ] = ( beta === 0.0 ) ? alpha * temp : ( alpha * temp ) + ( beta * C[ p ] );
			}
		}
	}
	return C;
}
