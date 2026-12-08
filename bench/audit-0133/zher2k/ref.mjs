// Straight translation of reference ZHER2K (BLAS 3.12.1), same signature as lib/blas/zher2k/lib/base.js.
// Complex product as gfortran: (a*c - b*d, a*d + b*c). Real*complex is componentwise (value-identical, CONVENTIONS C6).
import { reinterpret, real, imag } from '../../../lib/util.js';
import mixed from '../../../lib/mixed.js';
export default function zher2k( uplo, trans, N, K, alpha, A, sa1, sa2, offA, B, sb1, sb2, offB, beta, C, sc1, sc2, offC ) {
	const up = uplo === 'upper';
	const aR = real( alpha ), aI = imag( alpha );
	const Av = reinterpret( A, 0 ), Bv = reinterpret( B, 0 ), Cv = reinterpret( C, 0 );
	const oA = offA*2, oB = offB*2, oC = offC*2; sa1 *= 2; sa2 *= 2; sb1 *= 2; sb2 *= 2; sc1 *= 2; sc2 *= 2;
	let i, j, l, p, i0, i1;
	if ( N === 0 || ( ( ( aR === 0.0 && aI === 0.0 ) || K === 0 ) && beta === 1.0 ) ) return C;
	const scale = ( j ) => {
		i0 = up ? 0 : j; i1 = up ? j + 1 : N;
		for ( i = i0; i < i1; i++ ) {
			p = oC + i*sc1 + j*sc2;
			if ( beta === 0.0 ) { Cv[ p ] = 0.0; Cv[ p+1 ] = 0.0; }
			else if ( i === j ) { Cv[ p ] = beta * Cv[ p ]; Cv[ p+1 ] = 0.0; }
			else { const x = Cv[ p ], y = Cv[ p+1 ]; Cv[ p ] = mixed.rmulRe( beta, x, y ); Cv[ p+1 ] = mixed.rmulIm( beta, x, y ); }
		}
	};
	if ( aR === 0.0 && aI === 0.0 ) { for ( j = 0; j < N; j++ ) scale( j ); return C; }
	if ( trans === 'no-transpose' ) {
		for ( j = 0; j < N; j++ ) {
			if ( beta !== 1.0 ) scale( j );
			else Cv[ oC + j*sc1 + j*sc2 + 1 ] = 0.0;
			i0 = up ? 0 : j; i1 = up ? j + 1 : N;
			for ( l = 0; l < K; l++ ) {
				const pa = oA + j*sa1 + l*sa2, pb = oB + j*sb1 + l*sb2;
				const ajR = Av[ pa ], ajI = Av[ pa+1 ], bjR = Bv[ pb ], bjI = Bv[ pb+1 ];
				if ( ajR !== 0.0 || ajI !== 0.0 || bjR !== 0.0 || bjI !== 0.0 ) {
					// TEMP1 = ALPHA*DCONJG(B(J,L)); TEMP2 = DCONJG(ALPHA*A(J,L))
					const t1R = ( aR*bjR ) - ( aI*( -bjI ) ), t1I = ( aR*( -bjI ) ) + ( aI*bjR );
					const t2R = ( aR*ajR ) - ( aI*ajI ), t2I = -( ( aR*ajI ) + ( aI*ajR ) );
					for ( i = i0; i < i1; i++ ) {
						p = oC + i*sc1 + j*sc2;
						const qa = oA + i*sa1 + l*sa2, qb = oB + i*sb1 + l*sb2;
						const xR = Av[ qa ], xI = Av[ qa+1 ], yR = Bv[ qb ], yI = Bv[ qb+1 ];
						const p1R = ( xR*t1R ) - ( xI*t1I ), p1I = ( xR*t1I ) + ( xI*t1R );
						const p2R = ( yR*t2R ) - ( yI*t2I ), p2I = ( yR*t2I ) + ( yI*t2R );
						if ( i === j ) {
							Cv[ p ] = Cv[ p ] + ( p1R + p2R );
							Cv[ p+1 ] = 0.0;
						} else {
							Cv[ p ] = ( Cv[ p ] + p1R ) + p2R;
							Cv[ p+1 ] = ( Cv[ p+1 ] + p1I ) + p2I;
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
				let s1R = 0.0, s1I = 0.0, s2R = 0.0, s2I = 0.0;
				for ( l = 0; l < K; l++ ) {
					const ai = oA + l*sa1 + i*sa2, aj = oA + l*sa1 + j*sa2, bi = oB + l*sb1 + i*sb2, bj = oB + l*sb1 + j*sb2;
					const xR = Av[ ai ], xI = -Av[ ai+1 ], yR = Bv[ bj ], yI = Bv[ bj+1 ];
					const uR = Bv[ bi ], uI = -Bv[ bi+1 ], vR = Av[ aj ], vI = Av[ aj+1 ];
					s1R = s1R + ( ( xR*yR ) - ( xI*yI ) ); s1I = s1I + ( ( xR*yI ) + ( xI*yR ) );
					s2R = s2R + ( ( uR*vR ) - ( uI*vI ) ); s2I = s2I + ( ( uR*vI ) + ( uI*vR ) );
				}
				const q1R = ( aR*s1R ) - ( aI*s1I ), q1I = ( aR*s1I ) + ( aI*s1R );
				const q2R = ( aR*s2R ) - ( ( -aI )*s2I ), q2I = ( aR*s2I ) + ( ( -aI )*s2R );
				if ( i === j ) {
					Cv[ p ] = ( beta === 0.0 ) ? q1R + q2R : ( beta*Cv[ p ] ) + ( q1R + q2R );
					Cv[ p+1 ] = 0.0;
				} else if ( beta === 0.0 ) {
					Cv[ p ] = q1R + q2R; Cv[ p+1 ] = q1I + q2I;
				} else {
					const x = Cv[ p ], y = Cv[ p+1 ]; Cv[ p ] = ( mixed.rmulRe( beta, x, y ) + q1R ) + q2R; Cv[ p+1 ] = ( mixed.rmulIm( beta, x, y ) + q1I ) + q2I;
				}
			}
		}
	}
	return C;
}
