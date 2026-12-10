// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqp2 from './../lib/strided.js';

// FIXTURES //

import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import rect_4x3 from './fixtures/rect_4x3.json' with { type: 'json' };
import offset_1 from './fixtures/offset_1.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import collinear_norm_recomp from './fixtures/collinear_norm_recomp.json' with { type: 'json' };
import square_collinear from './fixtures/square_collinear.json' with { type: 'json' };
import complex_modulus from './fixtures/complex_modulus.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Compute column norms of complex matrix A(startRow:M-1, 0:N-1).
* A is col-major with strideA1=1, strideA2=LDA (complex elements).
*/
function colNorms( M, N, startRow, A, LDA, offsetA ) {
	const buf = reinterpret( A, 0 );
	const vn = new Float64Array( N );
	let re, im, s, i, j;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = startRow; i < M; i++ ) {
			re = buf[ offsetA + 2 * ( i + j * LDA ) ];
			im = buf[ offsetA + 2 * ( i + j * LDA ) + 1 ];
			s += re * re + im * im;
		}
		vn[ j ] = Math.sqrt( s );
	}
	return vn;
}

/**
* Converts the reference's 1-based column indices to the 0-based indices the JS uses.
*
* @private
* @param {Array<integer>} arr - 1-based indices from the Fortran fixture
* @returns {Array<integer>} 0-based indices
*/
function toZeroBased( arr ) {
	return arr.map( function map( v ) {
		return v - 1;
	});
}

// TESTS //

test( 'zlaqp2: basic 3x3 matrix permutes the 0-based JPVT as the reference does', function t() {
	const tc = basic_3x3;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );
	// A = [1+0i 2+1i 3+0i; 0+1i 1+0i 2+1i; 1+1i 0+0i 1+0i] col-major
	Av[0]=1; Av[1]=0; Av[2]=0; Av[3]=1; Av[4]=1; Av[5]=1;
	Av[2*LDA]=2; Av[2*LDA+1]=1; Av[2*LDA+2]=1; Av[2*LDA+3]=0; Av[2*LDA+4]=0; Av[2*LDA+5]=0;
	Av[4*LDA]=3; Av[4*LDA+1]=0; Av[4*LDA+2]=2; Av[4*LDA+3]=1; Av[4*LDA+4]=1; Av[4*LDA+5]=0;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 3, 3, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 3, 3, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 36 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: 4x3 matrix', function t() {
	const tc = rect_4x3;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );
	// A = [1+0i 0+2i 3+1i; 2+1i 1+0i 0+0i; 0+0i 3+1i 1+0i; 1+1i 2+0i 2+1i]
	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=1; Av[4]=0; Av[5]=0; Av[6]=1; Av[7]=1;
	Av[2*LDA]=0; Av[2*LDA+1]=2; Av[2*LDA+2]=1; Av[2*LDA+3]=0; Av[2*LDA+4]=3; Av[2*LDA+5]=1; Av[2*LDA+6]=2; Av[2*LDA+7]=0;
	Av[4*LDA]=3; Av[4*LDA+1]=1; Av[4*LDA+2]=0; Av[4*LDA+3]=0; Av[4*LDA+4]=1; Av[4*LDA+5]=0; Av[4*LDA+6]=2; Av[4*LDA+7]=1;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 4, 3, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 4, 3, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 48 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: with offset=1', function t() {
	const tc = offset_1;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );
	// A = [5+0i 1+0i 2+0i; 0+0i 1+1i 2+0i; 0+0i 3+0i 0+1i; 0+0i 2+1i 1+0i]
	Av[0]=5; Av[1]=0; Av[2]=0; Av[3]=0; Av[4]=0; Av[5]=0; Av[6]=0; Av[7]=0;
	Av[2*LDA]=1; Av[2*LDA+1]=0; Av[2*LDA+2]=1; Av[2*LDA+3]=1; Av[2*LDA+4]=3; Av[2*LDA+5]=0; Av[2*LDA+6]=2; Av[2*LDA+7]=1;
	Av[4*LDA]=2; Av[4*LDA+1]=0; Av[4*LDA+2]=2; Av[4*LDA+3]=0; Av[4*LDA+4]=0; Av[4*LDA+5]=1; Av[4*LDA+6]=1; Av[4*LDA+7]=0;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 4, 3, 1, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 4, 3, 1, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 48 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: 1x1 matrix', function t() {
	const tc = one_by_one;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );
	Av[0] = 3; Av[1] = 4;

	const JPVT = new Int32Array( [ 0 ] );
	const TAU = new Complex128Array( 1 );
	const VN1 = new Float64Array( [ 5.0 ] );
	const VN2 = new Float64Array( [ 5.0 ] );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 1, 1, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 2 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: collinear columns (norm recomputation)', function t() {
	const tc = collinear_norm_recomp;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );

	// Nearly collinear columns (same as Fortran test)
	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=0; Av[4]=3; Av[5]=0; Av[6]=4; Av[7]=0; Av[8]=5; Av[9]=0; Av[10]=6; Av[11]=0;
	Av[2*LDA]=1; Av[2*LDA+1]=1e-10; Av[2*LDA+2]=2; Av[2*LDA+3]=1e-10; Av[2*LDA+4]=3; Av[2*LDA+5]=1e-10; Av[2*LDA+6]=4; Av[2*LDA+7]=1e-10; Av[2*LDA+8]=5; Av[2*LDA+9]=1e-10; Av[2*LDA+10]=6; Av[2*LDA+11]=1e-10;
	Av[4*LDA]=1; Av[4*LDA+1]=0; Av[4*LDA+2]=2; Av[4*LDA+3]=0; Av[4*LDA+4]=3; Av[4*LDA+5]=0; Av[4*LDA+6]=4; Av[4*LDA+7]=0; Av[4*LDA+8]=5; Av[4*LDA+9]=0; Av[4*LDA+10]=6.0000000001; Av[4*LDA+11]=0;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 6, 3, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 6, 3, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 72 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: square collinear (offpi == M-1 norm zero path)', function t() {
	const tc = square_collinear;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );

	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=0; Av[4]=3; Av[5]=0;
	Av[2*LDA]=1; Av[2*LDA+1]=1e-14; Av[2*LDA+2]=2; Av[2*LDA+3]=1e-14; Av[2*LDA+4]=3; Av[2*LDA+5]=1e-14;
	Av[4*LDA]=1; Av[4*LDA+1]=0; Av[4*LDA+2]=2; Av[4*LDA+3]=1e-14; Av[4*LDA+4]=3; Av[4*LDA+5]=0;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 3, 3, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 3, 3, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assertArrayClose( Array.from( Av.subarray( 0, 36 ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
});

test( 'zlaqp2: offset collinear last row (offpi=M-1 zero norm path)', function t() {
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );

	Av[0]=5; Av[1]=0; Av[2]=4; Av[3]=0; Av[4]=1; Av[5]=0; Av[6]=2; Av[7]=0;
	Av[2*LDA]=3; Av[2*LDA+1]=0; Av[2*LDA+2]=2; Av[2*LDA+3]=0; Av[2*LDA+4]=1; Av[2*LDA+5]=1e-15; Av[2*LDA+6]=2; Av[2*LDA+7]=1e-15;
	Av[4*LDA]=1; Av[4*LDA+1]=0; Av[4*LDA+2]=0; Av[4*LDA+3]=0; Av[4*LDA+4]=1; Av[4*LDA+5]=0; Av[4*LDA+6]=2; Av[4*LDA+7]=1e-15;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = colNorms( 4, 3, 2, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 4, 3, 2, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	// Just verify it completes without error and JPVT is a valid permutation
	const perm = Array.from( JPVT ).sort( function cmp( a, b ) { return a - b; } );
	assert.deepStrictEqual( perm, [ 0, 1, 2 ], 'JPVT is a valid 0-based permutation' );
});

test( 'zlaqp2: N=0 quick return', function t() {
	const A = new Complex128Array( 10 );
	const JPVT = new Int32Array( 1 );
	const TAU = new Complex128Array( 1 );
	const VN1 = new Float64Array( 1 );
	const VN2 = new Float64Array( 1 );
	const WORK = new Complex128Array( 5 );

	zlaqp2( 3, 0, 0, A, 1, 3, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );
	assert.ok( true, 'no crash' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zlaqp2: the norm update ABS( A(OFFPI,J) ) / VN1(J) matches the reference bit for bit (complex ABS is hypot)', function t() {
	const tc = complex_modulus;
	const LDA = 6;
	const A = new Complex128Array( LDA * 6 );
	const Av = reinterpret( A, 0 );
	Av[ 0 ] = -0.8; Av[ 1 ] = -0.9;
	Av[ 2 ] = 0.3; Av[ 3 ] = -0.6;
	Av[ 4 ] = 0.1; Av[ 5 ] = 0.2;
	Av[ 12 ] = -0.5; Av[ 13 ] = -1;
	Av[ 14 ] = -0.2; Av[ 15 ] = -0.2;
	Av[ 16 ] = 0.3; Av[ 17 ] = -0.3;
	Av[ 24 ] = 1; Av[ 25 ] = -0.6;
	Av[ 26 ] = 0.5; Av[ 27 ] = 0.7;
	Av[ 28 ] = 0; Av[ 29 ] = 1;

	const JPVT = new Int32Array( [ 0, 1, 2 ] );
	const TAU = new Complex128Array( 3 );
	const VN1 = new Float64Array( tc.vn1_in );
	const VN2 = new Float64Array( tc.vn1_in );
	const WORK = new Complex128Array( 20 );

	zlaqp2( 3, 3, 0, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, WORK, 1, 0 );

	assert.deepStrictEqual( Array.from( Av.subarray( 0, 36 ) ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), toZeroBased( tc.jpvt ), 'jpvt' );
	assert.deepStrictEqual( Array.from( VN1 ), tc.vn1, 'vn1' );
	assert.deepStrictEqual( Array.from( VN2 ), tc.vn2, 'vn2' );
});
