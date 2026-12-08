// Prototype: dgemv in the reference's per-element order (ticket 0133 audit). Scratch only.
// Derived from lib/blas/dgemv/lib/base.js. Changes:
//  (1) no-transpose, axpy form: `y = y + t0*a0 + t1*a1 + t2*a2 + t3*a3` (left to right) instead of `y += (t0*a0 + ... )`.
//  (2) no-transpose with B's rows unit-stride: "dot form seeded with y": acc = y[i]; acc = acc + (alpha*x[j])*A[i,j],
//      four rows per pass (same chain as the reference axpy, walked row-wise).
//  (3) transpose: always the dot form (it is the reference's order); when B's columns are the unit-stride dimension
//      (row-major A) the strip walks A with the large stride (small problems) or accumulates the reference's TEMPs in a per-call scratch array (large problems).

// Transpose with row-major A: below this many elements the strided strip is cheapest; above it the scratch
// accumulator (allocated per call, O(leny)) keeps the walk unit-stride. TRANS_SCRATCH=0|1 forces one path (testing).
const SCRATCH_MIN = process.env.TRANS_SCRATCH === '1' ? 0 : ( process.env.TRANS_SCRATCH === '0' ? Infinity : 4096 );

function dgemv( trans, M, N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let leny, lenx, sb1, sb2, s0, s1, s2, s3, t0, t1, t2, t3, xv, m4, a0, a1;
	let a2, a3, ix, iy, jx, jy, i, j;

	const noTrans = ( trans === 'no-transpose' );
	if ( M === 0 || N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return y;
	}
	if ( noTrans ) {
		leny = M; lenx = N; sb1 = strideA1; sb2 = strideA2;
	} else {
		leny = N; lenx = M; sb1 = strideA2; sb2 = strideA1;
	}
	if ( beta !== 1.0 ) {
		iy = offsetY;
		if ( beta === 0.0 ) {
			for ( i = 0; i < leny; i++ ) { y[ iy ] = 0.0; iy += strideY; }
		} else {
			for ( i = 0; i < leny; i++ ) { y[ iy ] *= beta; iy += strideY; }
		}
	}
	if ( alpha === 0.0 ) {
		return y;
	}
	const rowsUnit = Math.abs( sb2 ) <= Math.abs( sb1 );
	if ( noTrans && rowsUnit ) {
		// Dot form seeded with y: y[i] = (((y[i] + t_0*B[i,0]) + t_1*B[i,1]) + ...), t_j = alpha*x[j]
		m4 = leny - ( leny % 4 );
		iy = offsetY;
		for ( i = 0; i < m4; i += 4 ) {
			s0 = y[ iy ];
			s1 = y[ iy + strideY ];
			s2 = y[ iy + ( 2 * strideY ) ];
			s3 = y[ iy + ( 3 * strideY ) ];
			a0 = offsetA + ( i * sb1 ); a1 = a0 + sb1; a2 = a1 + sb1; a3 = a2 + sb1;
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				xv = alpha * x[ ix ];
				s0 += xv * A[ a0 ];
				s1 += xv * A[ a1 ];
				s2 += xv * A[ a2 ];
				s3 += xv * A[ a3 ];
				a0 += sb2; a1 += sb2; a2 += sb2; a3 += sb2;
				ix += strideX;
			}
			y[ iy ] = s0;
			y[ iy + strideY ] = s1;
			y[ iy + ( 2 * strideY ) ] = s2;
			y[ iy + ( 3 * strideY ) ] = s3;
			iy += 4 * strideY;
		}
		for ( ; i < leny; i++ ) {
			s0 = y[ iy ];
			a0 = offsetA + ( i * sb1 );
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				s0 += ( alpha * x[ ix ] ) * A[ a0 ];
				a0 += sb2;
				ix += strideX;
			}
			y[ iy ] = s0;
			iy += strideY;
		}
	} else if ( noTrans ) {
		// Axpy form, four columns per pass, reference association
		m4 = lenx - ( lenx % 4 );
		jx = offsetX;
		for ( j = 0; j < m4; j += 4 ) {
			t0 = alpha * x[ jx ];
			t1 = alpha * x[ jx + strideX ];
			t2 = alpha * x[ jx + ( 2 * strideX ) ];
			t3 = alpha * x[ jx + ( 3 * strideX ) ];
			a0 = offsetA + ( j * sb2 ); a1 = a0 + sb2; a2 = a1 + sb2; a3 = a2 + sb2;
			jy = offsetY;
			for ( i = 0; i < leny; i++ ) {
				y[ jy ] = y[ jy ] + ( t0 * A[ a0 ] ) + ( t1 * A[ a1 ] ) + ( t2 * A[ a2 ] ) + ( t3 * A[ a3 ] );
				a0 += sb1; a1 += sb1; a2 += sb1; a3 += sb1;
				jy += strideY;
			}
			jx += 4 * strideX;
		}
		for ( ; j < lenx; j++ ) {
			t0 = alpha * x[ jx ];
			a0 = offsetA + ( j * sb2 );
			jy = offsetY;
			for ( i = 0; i < leny; i++ ) {
				y[ jy ] += t0 * A[ a0 ];
				a0 += sb1;
				jy += strideY;
			}
			jx += strideX;
		}
	} else if ( rowsUnit || lenx * leny < SCRATCH_MIN ) {
		// Dot form (the reference's transpose order), four outputs per pass
		m4 = leny - ( leny % 4 );
		iy = offsetY;
		for ( i = 0; i < m4; i += 4 ) {
			s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;
			a0 = offsetA + ( i * sb1 ); a1 = a0 + sb1; a2 = a1 + sb1; a3 = a2 + sb1;
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				xv = x[ ix ];
				s0 += A[ a0 ] * xv;
				s1 += A[ a1 ] * xv;
				s2 += A[ a2 ] * xv;
				s3 += A[ a3 ] * xv;
				a0 += sb2; a1 += sb2; a2 += sb2; a3 += sb2;
				ix += strideX;
			}
			y[ iy ] += alpha * s0;
			y[ iy + strideY ] += alpha * s1;
			y[ iy + ( 2 * strideY ) ] += alpha * s2;
			y[ iy + ( 3 * strideY ) ] += alpha * s3;
			iy += 4 * strideY;
		}
		for ( ; i < leny; i++ ) {
			s0 = 0.0;
			a0 = offsetA + ( i * sb1 );
			ix = offsetX;
			for ( j = 0; j < lenx; j++ ) {
				s0 += A[ a0 ] * x[ ix ];
				a0 += sb2;
				ix += strideX;
			}
			y[ iy ] += alpha * s0;
			iy += strideY;
		}
	} else {
		// Transpose, row-major: accumulate the reference's TEMPs in a scratch array, walking A's unit-stride rows
		const w = new Float64Array( leny );
		m4 = lenx - ( lenx % 4 );
		jx = offsetX;
		for ( j = 0; j < m4; j += 4 ) {
			t0 = x[ jx ]; t1 = x[ jx + strideX ]; t2 = x[ jx + ( 2 * strideX ) ]; t3 = x[ jx + ( 3 * strideX ) ];
			a0 = offsetA + ( j * sb2 ); a1 = a0 + sb2; a2 = a1 + sb2; a3 = a2 + sb2;
			for ( i = 0; i < leny; i++ ) {
				w[ i ] = w[ i ] + ( A[ a0 ] * t0 ) + ( A[ a1 ] * t1 ) + ( A[ a2 ] * t2 ) + ( A[ a3 ] * t3 );
				a0 += sb1; a1 += sb1; a2 += sb1; a3 += sb1;
			}
			jx += 4 * strideX;
		}
		for ( ; j < lenx; j++ ) {
			t0 = x[ jx ];
			a0 = offsetA + ( j * sb2 );
			for ( i = 0; i < leny; i++ ) {
				w[ i ] += A[ a0 ] * t0;
				a0 += sb1;
			}
			jx += strideX;
		}
		iy = offsetY;
		for ( i = 0; i < leny; i++ ) {
			y[ iy ] += alpha * w[ i ];
			iy += strideY;
		}
	}
	return y;
}

export default dgemv;
