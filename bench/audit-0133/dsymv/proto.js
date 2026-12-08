// PROTOTYPE (ticket 0133 audit, scratch only): dsymv in the reference's per-element order.
//
// Derived from lib/blas/dsymv/lib/base.js. Changes:
//  (1) No symmetry normalization: `uplo` picks the reference's order (upper: y_i = ((y_i + t_i*a_ii) + alpha*s_i) + sum_{j>i} t_j*a_ij,
//      s_i = sum_{k<i} a_ki*x_k; lower: y_i = (y_i + sum_{j<i} t_j*a_ij + t_i*a_ii) + alpha*s_i, s_i = sum_{k>i} a_ki*x_k).
//      Normalizing via symmetry swaps which half of each row is the "axpy" part and which the "dot" part.
//  (2) Column kernels (column stride is the large one, i.e. col-major): base.js's four-column blocking with every
//      grouped sum `y += (p0 + p1 + ...)` / `s += (p0 + p1)` / `y += (t*a + alpha*s)` written left to right.
//  (3) Row kernels (row-major): the same chains walked by rows, four rows per pass, with the reference's TEMP2s in a
//      per-call scratch array s (N doubles), used from N >= ROW_MIN (below that the strided column walk is cheaper).
//      ROWS=0|1 forces the column|row kernels (testing / timing).

const ROW_MIN = process.env.ROWS === '0' ? Infinity : ( process.env.ROWS === '1' ? 0 : 128 );

function colUpper( N, alpha, A, sa1, sa2, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let temp1, temp2, a0v, a1v, a2v, a3v, ia0, ia1, ia2, ia3, xv, s0, s1, s2, s3, t0, t1, t2, t3, ia, ix, iy, i, j;
	const n4 = N - ( N % 4 );
	let jx = offsetX;
	let jy = offsetY;
	for ( j = 0; j < n4; j += 4 ) {
		t0 = alpha * x[ jx ];
		t1 = alpha * x[ jx + strideX ];
		t2 = alpha * x[ jx + ( 2 * strideX ) ];
		t3 = alpha * x[ jx + ( 3 * strideX ) ];
		s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;
		ia0 = offsetA + ( j * sa2 ); ia1 = ia0 + sa2; ia2 = ia1 + sa2; ia3 = ia2 + sa2;
		ix = offsetX;
		iy = offsetY;
		for ( i = 0; i < j; i++ ) {
			xv = x[ ix ];
			a0v = A[ ia0 ]; a1v = A[ ia1 ]; a2v = A[ ia2 ]; a3v = A[ ia3 ];
			y[ iy ] = y[ iy ] + ( t0 * a0v ) + ( t1 * a1v ) + ( t2 * a2v ) + ( t3 * a3v );
			s0 += a0v * xv; s1 += a1v * xv; s2 += a2v * xv; s3 += a3v * xv;
			ia0 += sa1; ia1 += sa1; ia2 += sa1; ia3 += sa1;
			ix += strideX;
			iy += strideY;
		}
		y[ jy ] = y[ jy ] + ( t0 * A[ ia0 ] ) + ( alpha * s0 );
		a0v = A[ ia1 ];
		y[ jy ] += t1 * a0v;
		s1 += a0v * x[ ix ];
		y[ jy + strideY ] = y[ jy + strideY ] + ( t1 * A[ ia1 + sa1 ] ) + ( alpha * s1 );
		a0v = A[ ia2 ];
		a1v = A[ ia2 + sa1 ];
		y[ jy ] += t2 * a0v;
		y[ jy + strideY ] += t2 * a1v;
		s2 = s2 + ( a0v * x[ ix ] ) + ( a1v * x[ ix + strideX ] );
		y[ jy + ( 2 * strideY ) ] = y[ jy + ( 2 * strideY ) ] + ( t2 * A[ ia2 + ( 2 * sa1 ) ] ) + ( alpha * s2 );
		a0v = A[ ia3 ];
		a1v = A[ ia3 + sa1 ];
		a2v = A[ ia3 + ( 2 * sa1 ) ];
		y[ jy ] += t3 * a0v;
		y[ jy + strideY ] += t3 * a1v;
		y[ jy + ( 2 * strideY ) ] += t3 * a2v;
		s3 = s3 + ( a0v * x[ ix ] ) + ( a1v * x[ ix + strideX ] ) + ( a2v * x[ ix + ( 2 * strideX ) ] );
		y[ jy + ( 3 * strideY ) ] = y[ jy + ( 3 * strideY ) ] + ( t3 * A[ ia3 + ( 3 * sa1 ) ] ) + ( alpha * s3 );
		jx += 4 * strideX;
		jy += 4 * strideY;
	}
	for ( ; j < N; j++ ) {
		temp1 = alpha * x[ jx ];
		temp2 = 0.0;
		ix = offsetX;
		iy = offsetY;
		ia = offsetA + ( j * sa2 );
		for ( i = 0; i < j; i++ ) {
			y[ iy ] += temp1 * A[ ia ];
			temp2 += A[ ia ] * x[ ix ];
			ia += sa1;
			ix += strideX;
			iy += strideY;
		}
		y[ jy ] = y[ jy ] + ( temp1 * A[ ia ] ) + ( alpha * temp2 );
		jx += strideX;
		jy += strideY;
	}
}

// Lower: element (i, j), i >= j, at offsetA + i*sr + j*sc (sr = strideA1, sc = strideA2).
function colLower( N, alpha, A, sr, sc, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let temp1, temp2, a0v, a1v, a2v, a3v, ia0, ia1, ia2, ia3, xv, s0, s1, s2, s3, t0, t1, t2, t3, ia, ix, iy, i, j;
	const n4 = N - ( N % 4 );
	let jx = offsetX;
	let jy = offsetY;
	for ( j = 0; j < n4; j += 4 ) {
		t0 = alpha * x[ jx ];
		t1 = alpha * x[ jx + strideX ];
		t2 = alpha * x[ jx + ( 2 * strideX ) ];
		t3 = alpha * x[ jx + ( 3 * strideX ) ];
		s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;
		ia = offsetA + ( j * sc ) + ( j * sr );
		y[ jy ] += t0 * A[ ia ];
		a0v = A[ ia + sr ];
		a1v = A[ ia + ( 2 * sr ) ];
		a2v = A[ ia + ( 3 * sr ) ];
		y[ jy + strideY ] += t0 * a0v;
		y[ jy + ( 2 * strideY ) ] += t0 * a1v;
		y[ jy + ( 3 * strideY ) ] += t0 * a2v;
		s0 = s0 + ( a0v * x[ jx + strideX ] ) + ( a1v * x[ jx + ( 2 * strideX ) ] ) + ( a2v * x[ jx + ( 3 * strideX ) ] );
		ia += sc + sr;
		y[ jy + strideY ] += t1 * A[ ia ];
		a0v = A[ ia + sr ];
		a1v = A[ ia + ( 2 * sr ) ];
		y[ jy + ( 2 * strideY ) ] += t1 * a0v;
		y[ jy + ( 3 * strideY ) ] += t1 * a1v;
		s1 = s1 + ( a0v * x[ jx + ( 2 * strideX ) ] ) + ( a1v * x[ jx + ( 3 * strideX ) ] );
		ia += sc + sr;
		y[ jy + ( 2 * strideY ) ] += t2 * A[ ia ];
		a0v = A[ ia + sr ];
		y[ jy + ( 3 * strideY ) ] += t2 * a0v;
		s2 += a0v * x[ jx + ( 3 * strideX ) ];
		ia += sc + sr;
		y[ jy + ( 3 * strideY ) ] += t3 * A[ ia ];
		ia0 = offsetA + ( j * sc ) + ( ( j + 4 ) * sr ); ia1 = ia0 + sc; ia2 = ia1 + sc; ia3 = ia2 + sc;
		ix = jx + ( 4 * strideX );
		iy = jy + ( 4 * strideY );
		for ( i = j + 4; i < N; i++ ) {
			xv = x[ ix ];
			a0v = A[ ia0 ]; a1v = A[ ia1 ]; a2v = A[ ia2 ]; a3v = A[ ia3 ];
			y[ iy ] = y[ iy ] + ( t0 * a0v ) + ( t1 * a1v ) + ( t2 * a2v ) + ( t3 * a3v );
			s0 += a0v * xv; s1 += a1v * xv; s2 += a2v * xv; s3 += a3v * xv;
			ia0 += sr; ia1 += sr; ia2 += sr; ia3 += sr;
			ix += strideX;
			iy += strideY;
		}
		y[ jy ] += alpha * s0;
		y[ jy + strideY ] += alpha * s1;
		y[ jy + ( 2 * strideY ) ] += alpha * s2;
		y[ jy + ( 3 * strideY ) ] += alpha * s3;
		jx += 4 * strideX;
		jy += 4 * strideY;
	}
	for ( ; j < N; j++ ) {
		temp1 = alpha * x[ jx ];
		temp2 = 0.0;
		ia = offsetA + ( j * sc ) + ( j * sr );
		y[ jy ] += temp1 * A[ ia ];
		ix = jx;
		iy = jy;
		for ( i = j + 1; i < N; i++ ) {
			ia += sr;
			ix += strideX;
			iy += strideY;
			y[ iy ] += temp1 * A[ ia ];
			temp2 += A[ ia ] * x[ ix ];
		}
		y[ jy ] += alpha * temp2;
		jx += strideX;
		jy += strideY;
	}
}

// Upper, walked by rows (row i holds a_ij, j >= i, at offsetA + i*sr + j*sc with |sc| small).
// y_i = ((y_i + t_i*a_ii) + alpha*s_i) + t_{i+1}*a_{i,i+1} + ...; s_j accumulates a_ij*x_i over rows i < j in order.
function rowUpper( N, alpha, A, sr, sc, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let a0, a1, a2, a3, c0, c1, c2, c3, x0, x1, x2, x3, tj, v0, v1, v2, ia, ix, iy, jx, i, j;
	const s = new Float64Array( N );
	const n4 = N - ( N % 4 );
	ix = offsetX;
	iy = offsetY;
	for ( i = 0; i < n4; i += 4 ) {
		x0 = x[ ix ];
		x1 = x[ ix + strideX ];
		x2 = x[ ix + ( 2 * strideX ) ];
		x3 = x[ ix + ( 3 * strideX ) ];
		ia = offsetA + ( i * sr ) + ( i * sc );

		// 4x4 corner, row by row
		c0 = y[ iy ] + ( ( alpha * x0 ) * A[ ia ] ) + ( alpha * s[ i ] );
		v0 = A[ ia + sc ];
		v1 = A[ ia + ( 2 * sc ) ];
		v2 = A[ ia + ( 3 * sc ) ];
		c0 += ( alpha * x1 ) * v0;
		c0 += ( alpha * x2 ) * v1;
		c0 += ( alpha * x3 ) * v2;
		s[ i + 1 ] += v0 * x0;
		s[ i + 2 ] += v1 * x0;
		s[ i + 3 ] += v2 * x0;
		ia += sr + sc;
		c1 = y[ iy + strideY ] + ( ( alpha * x1 ) * A[ ia ] ) + ( alpha * s[ i + 1 ] );
		v0 = A[ ia + sc ];
		v1 = A[ ia + ( 2 * sc ) ];
		c1 += ( alpha * x2 ) * v0;
		c1 += ( alpha * x3 ) * v1;
		s[ i + 2 ] += v0 * x1;
		s[ i + 3 ] += v1 * x1;
		ia += sr + sc;
		c2 = y[ iy + ( 2 * strideY ) ] + ( ( alpha * x2 ) * A[ ia ] ) + ( alpha * s[ i + 2 ] );
		v0 = A[ ia + sc ];
		c2 += ( alpha * x3 ) * v0;
		s[ i + 3 ] += v0 * x2;
		ia += sr + sc;
		c3 = y[ iy + ( 3 * strideY ) ] + ( ( alpha * x3 ) * A[ ia ] ) + ( alpha * s[ i + 3 ] );

		// Rectangular part: columns j >= i+4 of the four rows
		a0 = offsetA + ( i * sr ) + ( ( i + 4 ) * sc ); a1 = a0 + sr; a2 = a1 + sr; a3 = a2 + sr;
		jx = ix + ( 4 * strideX );
		for ( j = i + 4; j < N; j++ ) {
			tj = alpha * x[ jx ];
			v0 = A[ a0 ]; v1 = A[ a1 ]; v2 = A[ a2 ];
			const v3 = A[ a3 ];
			c0 += tj * v0; c1 += tj * v1; c2 += tj * v2; c3 += tj * v3;
			s[ j ] = s[ j ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
			a0 += sc; a1 += sc; a2 += sc; a3 += sc;
			jx += strideX;
		}
		y[ iy ] = c0;
		y[ iy + strideY ] = c1;
		y[ iy + ( 2 * strideY ) ] = c2;
		y[ iy + ( 3 * strideY ) ] = c3;
		ix += 4 * strideX;
		iy += 4 * strideY;
	}
	for ( ; i < N; i++ ) {
		x0 = x[ ix ];
		ia = offsetA + ( i * sr ) + ( i * sc );
		c0 = y[ iy ] + ( ( alpha * x0 ) * A[ ia ] ) + ( alpha * s[ i ] );
		jx = ix + strideX;
		for ( j = i + 1; j < N; j++ ) {
			ia += sc;
			c0 += ( alpha * x[ jx ] ) * A[ ia ];
			s[ j ] += A[ ia ] * x0;
			jx += strideX;
		}
		y[ iy ] = c0;
		ix += strideX;
		iy += strideY;
	}
}

// Lower, walked by rows (row i holds a_ij, j <= i, at offsetA + i*sr + j*sc with |sc| small).
// y_i = (y_i + t_0*a_i0 + ... + t_i*a_ii) + alpha*s_i; s_j accumulates a_ij*x_i over rows i > j in order.
function rowLower( N, alpha, A, sr, sc, offsetA, x, strideX, offsetX, y, strideY, offsetY ) {
	let a0, a1, a2, a3, c0, c1, c2, c3, x0, x1, x2, x3, t0, t1, t2, t3, tj, v0, v1, v2, v3, ia, ix, iy, jx, i, j;
	const s = new Float64Array( N );
	const n4 = N - ( N % 4 );
	ix = offsetX;
	iy = offsetY;
	for ( i = 0; i < n4; i += 4 ) {
		x0 = x[ ix ];
		x1 = x[ ix + strideX ];
		x2 = x[ ix + ( 2 * strideX ) ];
		x3 = x[ ix + ( 3 * strideX ) ];
		c0 = y[ iy ];
		c1 = y[ iy + strideY ];
		c2 = y[ iy + ( 2 * strideY ) ];
		c3 = y[ iy + ( 3 * strideY ) ];

		// Rectangular part: columns j < i of the four rows
		a0 = offsetA + ( i * sr ); a1 = a0 + sr; a2 = a1 + sr; a3 = a2 + sr;
		jx = offsetX;
		for ( j = 0; j < i; j++ ) {
			tj = alpha * x[ jx ];
			v0 = A[ a0 ]; v1 = A[ a1 ]; v2 = A[ a2 ]; v3 = A[ a3 ];
			c0 += tj * v0; c1 += tj * v1; c2 += tj * v2; c3 += tj * v3;
			s[ j ] = s[ j ] + ( v0 * x0 ) + ( v1 * x1 ) + ( v2 * x2 ) + ( v3 * x3 );
			a0 += sc; a1 += sc; a2 += sc; a3 += sc;
			jx += strideX;
		}

		// 4x4 corner, row by row (a0..a3 sit at column i of each row)
		t0 = alpha * x0;
		t1 = alpha * x1;
		t2 = alpha * x2;
		t3 = alpha * x3;
		c0 += t0 * A[ a0 ];
		v0 = A[ a1 ];
		c1 += t0 * v0;
		s[ i ] += v0 * x1;
		c1 += t1 * A[ a1 + sc ];
		v0 = A[ a2 ];
		v1 = A[ a2 + sc ];
		c2 += t0 * v0;
		c2 += t1 * v1;
		s[ i ] += v0 * x2;
		s[ i + 1 ] += v1 * x2;
		c2 += t2 * A[ a2 + ( 2 * sc ) ];
		v0 = A[ a3 ];
		v1 = A[ a3 + sc ];
		v2 = A[ a3 + ( 2 * sc ) ];
		c3 += t0 * v0;
		c3 += t1 * v1;
		c3 += t2 * v2;
		s[ i ] += v0 * x3;
		s[ i + 1 ] += v1 * x3;
		s[ i + 2 ] += v2 * x3;
		c3 += t3 * A[ a3 + ( 3 * sc ) ];
		y[ iy ] = c0;
		y[ iy + strideY ] = c1;
		y[ iy + ( 2 * strideY ) ] = c2;
		y[ iy + ( 3 * strideY ) ] = c3;
		ix += 4 * strideX;
		iy += 4 * strideY;
	}
	for ( ; i < N; i++ ) {
		x0 = x[ ix ];
		c0 = y[ iy ];
		ia = offsetA + ( i * sr );
		jx = offsetX;
		for ( j = 0; j < i; j++ ) {
			c0 += ( alpha * x[ jx ] ) * A[ ia ];
			s[ j ] += A[ ia ] * x0;
			ia += sc;
			jx += strideX;
		}
		y[ iy ] = c0 + ( ( alpha * x0 ) * A[ ia ] );
		ix += strideX;
		iy += strideY;
	}
	iy = offsetY;
	for ( j = 0; j < N; j++ ) {
		y[ iy ] += alpha * s[ j ];
		iy += strideY;
	}
}

function dsymv( uplo, N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let iy, i;
	if ( N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return y;
	}
	if ( beta !== 1.0 ) {
		iy = offsetY;
		if ( beta === 0.0 ) {
			for ( i = 0; i < N; i++ ) { y[ iy ] = 0.0; iy += strideY; }
		} else {
			for ( i = 0; i < N; i++ ) { y[ iy ] *= beta; iy += strideY; }
		}
	}
	if ( alpha === 0.0 ) {
		return y;
	}
	const rowMajor = N >= ROW_MIN && Math.abs( strideA2 ) < Math.abs( strideA1 );
	if ( uplo === 'upper' ) {
		if ( rowMajor ) {
			rowUpper( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
		} else {
			colUpper( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
		}
	} else if ( rowMajor ) {
		rowLower( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
	} else {
		colLower( N, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, y, strideY, offsetY );
	}
	return y;
}

export default dsymv;
