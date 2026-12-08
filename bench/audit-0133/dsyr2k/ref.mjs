// Straight translation of reference DSYR2K (BLAS 3.12.1), same signature as lib/blas/dsyr2k/lib/base.js.
export default function dsyr2k( uplo, trans, N, K, alpha, A, sa1, sa2, oA, B, sb1, sb2, oB, beta, C, sc1, sc2, oC ) {
	const up = uplo === 'upper';
	let i, j, l, t1, t2, i0, i1;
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
				const bjl = B[ oB + j*sb1 + l*sb2 ];
				if ( ajl !== 0.0 || bjl !== 0.0 ) {
					t1 = alpha * bjl;
					t2 = alpha * ajl;
					for ( i = i0; i < i1; i++ ) {
						const p = oC + i*sc1 + j*sc2;
						C[ p ] = ( C[ p ] + ( A[ oA + i*sa1 + l*sa2 ] * t1 ) ) + ( B[ oB + i*sb1 + l*sb2 ] * t2 );
					}
				}
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( i = i0; i < i1; i++ ) {
				t1 = 0.0; t2 = 0.0;
				for ( l = 0; l < K; l++ ) {
					t1 = t1 + ( A[ oA + l*sa1 + i*sa2 ] * B[ oB + l*sb1 + j*sb2 ] );
					t2 = t2 + ( B[ oB + l*sb1 + i*sb2 ] * A[ oA + l*sa1 + j*sa2 ] );
				}
				const p = oC + i*sc1 + j*sc2;
				C[ p ] = ( beta === 0.0 ) ? ( alpha * t1 ) + ( alpha * t2 ) : ( ( beta * C[ p ] ) + ( alpha * t1 ) ) + ( alpha * t2 );
			}
		}
	}
	return C;
}
