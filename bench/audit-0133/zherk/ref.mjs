// Straight translation of reference ZHERK (BLAS 3.12.1), same signature as lib/blas/zherk/lib/base.js.
// Complex product as gfortran: (a*c - b*d, a*d + b*c). Real*complex is componentwise (value-identical, CONVENTIONS C6).
import { reinterpret } from '../../../lib/util.js';
import mixed from '../../../lib/mixed.js';
export default function zherk( uplo, trans, N, K, alpha, A, sa1, sa2, offA, beta, C, sc1, sc2, offC ) {
	const up = uplo === 'upper';
	const Av = reinterpret( A, 0 ); const Cv = reinterpret( C, 0 );
	const oA = offA*2, oC = offC*2; sa1 *= 2; sa2 *= 2; sc1 *= 2; sc2 *= 2;
	let i, j, l, p, i0, i1;
	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) return C;
	const scale = ( j ) => {
		i0 = up ? 0 : j; i1 = up ? j + 1 : N;
		for ( i = i0; i < i1; i++ ) {
			p = oC + i*sc1 + j*sc2;
			if ( beta === 0.0 ) { Cv[ p ] = 0.0; Cv[ p+1 ] = 0.0; }
			else if ( i === j ) { Cv[ p ] = beta * Cv[ p ]; Cv[ p+1 ] = 0.0; }
			else { const x = Cv[ p ], y = Cv[ p+1 ]; Cv[ p ] = mixed.rmulRe( beta, x, y ); Cv[ p+1 ] = mixed.rmulIm( beta, x, y ); }
		}
	};
	if ( alpha === 0.0 ) { for ( j = 0; j < N; j++ ) scale( j ); return C; }
	if ( trans === 'no-transpose' ) {
		for ( j = 0; j < N; j++ ) {
			if ( beta !== 1.0 ) scale( j );
			else Cv[ oC + j*sc1 + j*sc2 + 1 ] = 0.0;
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( l = 0; l < K; l++ ) {
				const pj = oA + j*sa1 + l*sa2;
				const ajR = Av[ pj ], ajI = Av[ pj+1 ];
				if ( ajR !== 0.0 || ajI !== 0.0 ) {
					const tR = mixed.rmulRe( alpha, ajR, -ajI ), tI = mixed.rmulIm( alpha, ajR, -ajI );
					for ( i = i0; i < i1; i++ ) {
						p = oC + i*sc1 + j*sc2;
						const pa = oA + i*sa1 + l*sa2;
						const aR = Av[ pa ], aI = Av[ pa+1 ];
						if ( i === j ) {
							Cv[ p ] = Cv[ p ] + ( ( tR*aR ) - ( tI*aI ) );
							Cv[ p+1 ] = 0.0;
						} else {
							Cv[ p ] = Cv[ p ] + ( ( tR*aR ) - ( tI*aI ) );
							Cv[ p+1 ] = Cv[ p+1 ] + ( ( tR*aI ) + ( tI*aR ) );
						}
					}
				}
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( i = i0; i < i1; i++ ) {
				p = oC + i*sc1 + j*sc2;
				let tR = 0.0, tI = 0.0;
				for ( l = 0; l < K; l++ ) {
					const pi = oA + l*sa1 + i*sa2, pj = oA + l*sa1 + j*sa2;
					const aR = Av[ pi ], aI = -Av[ pi+1 ], bR = Av[ pj ], bI = Av[ pj+1 ];
					if ( i === j ) {
						tR = tR + ( ( aR*bR ) - ( aI*bI ) );
					} else {
						tR = tR + ( ( aR*bR ) - ( aI*bI ) );
						tI = tI + ( ( aR*bI ) + ( aI*bR ) );
					}
				}
				if ( i === j ) {
					Cv[ p ] = ( beta === 0.0 ) ? alpha*tR : ( alpha*tR ) + ( beta*Cv[ p ] );
					Cv[ p+1 ] = 0.0;
				} else if ( beta === 0.0 ) {
					Cv[ p ] = mixed.rmulRe( alpha, tR, tI ); Cv[ p+1 ] = mixed.rmulIm( alpha, tR, tI );
				} else {
					const x = Cv[ p ], y = Cv[ p+1 ]; Cv[ p ] = mixed.rmulRe( alpha, tR, tI ) + mixed.rmulRe( beta, x, y ); Cv[ p+1 ] = mixed.rmulIm( alpha, tR, tI ) + mixed.rmulIm( beta, x, y );
				}
			}
		}
	}
	return C;
}
