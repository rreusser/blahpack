// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqps from './../lib/strided.js';

// FIXTURES //

import basic_4x3_nb2 from './fixtures/basic_4x3_nb2.json' with { type: 'json' };
import rect_6x4_nb3 from './fixtures/rect_6x4_nb3.json' with { type: 'json' };
import nb_1 from './fixtures/nb_1.json' with { type: 'json' };
import collinear_norm_recomp from './fixtures/collinear_norm_recomp.json' with { type: 'json' };
import offset_1 from './fixtures/offset_1.json' with { type: 'json' };
import complex_modulus from './fixtures/complex_modulus.json' with { type: 'json' };
import negcone_signed_zero from './fixtures/negcone_signed_zero.json' with { type: 'json' };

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

// TESTS //

test( 'zlaqps: basic 4x3 NB=2', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = basic_4x3_nb2;
	const LDA = 8;
	const LDF = 8;
	const M = 4;
	const N = 3;
	const NB = 2;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );

	// A = [1+0i 0+2i 3+1i; 2+1i 1+0i 0+0i; 0+0i 3+1i 1+0i; 1+1i 2+0i 2+1i]
	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=1; Av[4]=0; Av[5]=0; Av[6]=1; Av[7]=1;
	Av[2*LDA]=0; Av[2*LDA+1]=2; Av[2*LDA+2]=1; Av[2*LDA+3]=0; Av[2*LDA+4]=3; Av[2*LDA+5]=1; Av[2*LDA+6]=2; Av[2*LDA+7]=0;
	Av[4*LDA]=3; Av[4*LDA+1]=1; Av[4*LDA+2]=0; Av[4*LDA+3]=0; Av[4*LDA+4]=1; Av[4*LDA+5]=0; Av[4*LDA+6]=2; Av[4*LDA+7]=1;

	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * N );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	const kb = kbOut[ 0 ];

	assert.equal( kb, tc.kb, 'kb' );
	assertArrayClose( Array.from( Av.subarray( 0, tc.a.length ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ).subarray( 0, tc.tau.length ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
});

test( 'zlaqps: 6x4 NB=3', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = rect_6x4_nb3;
	const LDA = 8;
	const LDF = 8;
	const M = 6;
	const N = 4;
	const NB = 3;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );

	Av[0]=2; Av[1]=0; Av[2]=1; Av[3]=1; Av[4]=0; Av[5]=1; Av[6]=3; Av[7]=0; Av[8]=1; Av[9]=0; Av[10]=0; Av[11]=2;
	Av[2*LDA]=1; Av[2*LDA+1]=0; Av[2*LDA+2]=0; Av[2*LDA+3]=0; Av[2*LDA+4]=2; Av[2*LDA+5]=1; Av[2*LDA+6]=1; Av[2*LDA+7]=1; Av[2*LDA+8]=0; Av[2*LDA+9]=0; Av[2*LDA+10]=3; Av[2*LDA+11]=0;
	Av[4*LDA]=0; Av[4*LDA+1]=1; Av[4*LDA+2]=3; Av[4*LDA+3]=0; Av[4*LDA+4]=1; Av[4*LDA+5]=0; Av[4*LDA+6]=0; Av[4*LDA+7]=2; Av[4*LDA+8]=2; Av[4*LDA+9]=1; Av[4*LDA+10]=1; Av[4*LDA+11]=0;
	Av[6*LDA]=1; Av[6*LDA+1]=1; Av[6*LDA+2]=2; Av[6*LDA+3]=0; Av[6*LDA+4]=0; Av[6*LDA+5]=0; Av[6*LDA+6]=1; Av[6*LDA+7]=0; Av[6*LDA+8]=3; Av[6*LDA+9]=1; Av[6*LDA+10]=0; Av[6*LDA+11]=1;

	const JPVT = new Int32Array( [ 1, 2, 3, 4 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * N );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	const kb = kbOut[ 0 ];

	assert.equal( kb, tc.kb, 'kb' );
	assertArrayClose( Array.from( Av.subarray( 0, tc.a.length ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ).subarray( 0, tc.tau.length ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
});

test( 'zlaqps: NB=1', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = nb_1;
	const LDA = 8;
	const LDF = 8;
	const M = 3;
	const N = 3;
	const NB = 1;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );

	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=0; Av[4]=3; Av[5]=0;
	Av[2*LDA]=4; Av[2*LDA+1]=1; Av[2*LDA+2]=5; Av[2*LDA+3]=1; Av[2*LDA+4]=6; Av[2*LDA+5]=1;
	Av[4*LDA]=0; Av[4*LDA+1]=1; Av[4*LDA+2]=1; Av[4*LDA+3]=0; Av[4*LDA+4]=2; Av[4*LDA+5]=1;

	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * N );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	const kb = kbOut[ 0 ];

	assert.equal( kb, tc.kb, 'kb' );
	assertArrayClose( Array.from( Av.subarray( 0, tc.a.length ) ), tc.a, 1e-10, 'a' );
	// Only compare first kb tau values (the rest may have residual data)
	assertArrayClose( Array.from( reinterpret( TAU, 0 ).subarray( 0, 2 * kb ) ), tc.tau.slice( 0, 2 * kb ), 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
});

test( 'zlaqps: collinear columns (norm recomputation)', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = collinear_norm_recomp;
	const LDA = 8;
	const LDF = 8;
	const M = 6;
	const N = 3;
	const NB = 2;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );

	// Nearly collinear columns
	Av[0]=1; Av[1]=0; Av[2]=2; Av[3]=0; Av[4]=3; Av[5]=0; Av[6]=4; Av[7]=0; Av[8]=5; Av[9]=0; Av[10]=6; Av[11]=0;
	Av[2*LDA]=1; Av[2*LDA+1]=1e-10; Av[2*LDA+2]=2; Av[2*LDA+3]=1e-10; Av[2*LDA+4]=3; Av[2*LDA+5]=1e-10; Av[2*LDA+6]=4; Av[2*LDA+7]=1e-10; Av[2*LDA+8]=5; Av[2*LDA+9]=1e-10; Av[2*LDA+10]=6; Av[2*LDA+11]=1e-10;
	Av[4*LDA]=1; Av[4*LDA+1]=0; Av[4*LDA+2]=2; Av[4*LDA+3]=0; Av[4*LDA+4]=3; Av[4*LDA+5]=0; Av[4*LDA+6]=4; Av[4*LDA+7]=0; Av[4*LDA+8]=5; Av[4*LDA+9]=0; Av[4*LDA+10]=6.0000000001; Av[4*LDA+11]=0;

	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * N );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	const kb = kbOut[ 0 ];

	assert.equal( kb, tc.kb, 'kb' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
});

test( 'zlaqps: offset=1', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = offset_1;
	const LDA = 8;
	const LDF = 8;
	const M = 4;
	const N = 2;
	const NB = 2;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );

	Av[0]=5; Av[1]=0; Av[2]=0; Av[3]=0; Av[4]=0; Av[5]=0; Av[6]=0; Av[7]=0;
	Av[2*LDA]=1; Av[2*LDA+1]=0; Av[2*LDA+2]=2; Av[2*LDA+3]=1; Av[2*LDA+4]=1; Av[2*LDA+5]=0; Av[2*LDA+6]=3; Av[2*LDA+7]=0;

	const JPVT = new Int32Array( [ 1, 2 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 1, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * N );

	zlaqps( M, N, 1, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	const kb = kbOut[ 0 ];

	assert.equal( kb, tc.kb, 'kb' );
	assertArrayClose( Array.from( Av.subarray( 0, tc.a.length ) ), tc.a, 1e-10, 'a' );
	assertArrayClose( Array.from( reinterpret( TAU, 0 ).subarray( 0, tc.tau.length ) ), tc.tau, 1e-10, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
});

test( 'zlaqps: M=0 or N=0 factors no columns (kb=0)', function t() {
	const kbOut = new Int32Array( [ 7 ] );
	const A = new Complex128Array( 4 );
	const JPVT = new Int32Array( [ 1, 2 ] );
	const TAU = new Complex128Array( 2 );
	const VN1 = new Float64Array( 2 );
	const VN2 = new Float64Array( 2 );
	const AUXV = new Complex128Array( 2 );
	const F = new Complex128Array( 4 );

	zlaqps( 0, 2, 0, 2, kbOut, A, 1, 1, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, 2, 0 );
	assert.equal( kbOut[ 0 ], 0, 'kb (M=0)' );
	kbOut[ 0 ] = 7;
	zlaqps( 2, 0, 0, 2, kbOut, A, 1, 2, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, 1, 0 );
	assert.equal( kbOut[ 0 ], 0, 'kb (N=0)' );
	assert.deepStrictEqual( Array.from( JPVT ), [ 1, 2 ], 'jpvt untouched' );
});

test( 'zlaqps: no norm downdate after the last row (RK < LASTRK)', function t() {
	const kbOut = new Int32Array( 1 );
	const LDA = 2;
	const LDF = 3;
	const M = 2;
	const N = 3;
	const NB = 2;
	const A = new Complex128Array( [ 3, 1, 1, 0, 2, 0, 1, 1, 1, 2, 0, 1 ] );
	const Av = reinterpret( A, 0 );
	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = colNorms( M, N, 0, A, LDA, 0 );
	const VN2 = new Float64Array( VN1 );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * NB );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );
	assert.equal( kbOut[ 0 ], 2, 'kb' );

	// Step 2 works on the last row (RK = LASTRK = 2), so the reference skips the downdate: VN1(3) is still the norm of A(2:2,3) after step 1, i.e. |A(2,3)|.
	const re = Av[ 2 * ( 1 + ( 2 * LDA ) ) ];
	const im = Av[ ( 2 * ( 1 + ( 2 * LDA ) ) ) + 1 ];
	assertClose( VN1[ 2 ], Math.sqrt( ( re * re ) + ( im * im ) ), 1e-12, 'vn1[2]' );
	assert.ok( VN1[ 2 ] > 0.1, 'vn1[2] is not reset to zero' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zlaqps: the norm update ABS( A(RK,J) ) / VN1(J) matches the reference bit for bit (complex ABS is hypot)', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = complex_modulus;
	const LDA = 8;
	const LDF = 8;
	const M = 4;
	const N = 3;
	const NB = 2;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );
	Av[ 0 ] = 0.7; Av[ 1 ] = 0.5;
	Av[ 2 ] = 0.5; Av[ 3 ] = 0.5;
	Av[ 4 ] = 0.7; Av[ 5 ] = -0.4;
	Av[ 6 ] = 0.4; Av[ 7 ] = 0.7;
	Av[ 16 ] = -0.4; Av[ 17 ] = -0.9;
	Av[ 18 ] = 0.2; Av[ 19 ] = 0.5;
	Av[ 20 ] = 0.5; Av[ 21 ] = -0.8;
	Av[ 22 ] = 1; Av[ 23 ] = 0.4;
	Av[ 32 ] = 0.5; Av[ 33 ] = -0.3;
	Av[ 34 ] = -0.1; Av[ 35 ] = -0.7;
	Av[ 36 ] = -0.9; Av[ 37 ] = -0.1;
	Av[ 38 ] = -0.5; Av[ 39 ] = -0.2;

	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = new Float64Array( tc.vn1_in );
	const VN2 = new Float64Array( tc.vn1_in );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * NB );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );

	assert.equal( kbOut[ 0 ], tc.kb, 'kb' );
	assert.deepStrictEqual( Array.from( Av ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( Array.from( JPVT ), tc.jpvt, 'jpvt' );
	assert.deepStrictEqual( Array.from( VN1 ), tc.vn1, 'vn1' );
	assert.deepStrictEqual( Array.from( VN2 ), tc.vn2, 'vn2' );
	assert.deepStrictEqual( Array.from( reinterpret( F, 0 ) ), tc.f, 'f' );
});


// COMPLEX MINUS ONE (ticket 0147) //

/**
* Asserts that every zero of the expected array is matched with the same sign, and every other entry to 1e-14 relative (the reordered ZGEMM kernel rounds differently from the reference: ticket 0133).
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {string} msg - message prefix
*/
function assertSignedZeros( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( expected[ i ] === 0.0 ) {
			assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + ( Object.is( expected[ i ], -0.0 ) ? '-0' : '+0' ) + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
		} else {
			assertClose( actual[ i ], expected[ i ], 1e-14, msg + '[' + i + ']' );
		}
	}
}

test( 'zlaqps: the ZGEMV/ZGEMM alpha -CONE is (-1, -0), so signed zeros in the updated A match the reference', function t() {
	const kbOut = new Int32Array( 1 );
	const tc = negcone_signed_zero;
	const LDA = 8;
	const LDF = 8;
	const M = 4;
	const N = 3;
	const NB = 2;
	const A = new Complex128Array( LDA * N );
	const Av = reinterpret( A, 0 );
	Av[ 0 ] = 2.0; Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0; Av[ 3 ] = -1.0;
	Av[ 4 ] = 2.0; Av[ 5 ] = 0.0;
	Av[ 6 ] = -1.0; Av[ 7 ] = 1.0;
	Av[ 16 ] = 0.0; Av[ 17 ] = -1.0;
	Av[ 18 ] = 0.0; Av[ 19 ] = 0.5;
	Av[ 20 ] = -0.0; Av[ 21 ] = -1.0;
	Av[ 22 ] = 0.0; Av[ 23 ] = -1.0;
	Av[ 32 ] = -0.0; Av[ 33 ] = 0.5;
	Av[ 34 ] = 2.0; Av[ 35 ] = 0.0;
	Av[ 36 ] = 0.0; Av[ 37 ] = 0.0;
	Av[ 38 ] = 0.0; Av[ 39 ] = -0.0;

	const JPVT = new Int32Array( [ 1, 2, 3 ] );
	const TAU = new Complex128Array( N );
	const VN1 = new Float64Array( tc.vn1_in );
	const VN2 = new Float64Array( tc.vn1_in );
	const AUXV = new Complex128Array( NB );
	const F = new Complex128Array( LDF * NB );

	zlaqps( M, N, 0, NB, kbOut, A, 1, LDA, 0, JPVT, 1, 0, TAU, 1, 0, VN1, 1, 0, VN2, 1, 0, AUXV, 1, 0, F, 1, LDF, 0 );

	assert.equal( kbOut[ 0 ], tc.kb, 'kb' );
	assertSignedZeros( Array.from( Av ), tc.a, 'a' );
	assertSignedZeros( Array.from( reinterpret( TAU, 0 ) ), tc.tau, 'tau' );
	assertSignedZeros( Array.from( reinterpret( F, 0 ) ), tc.f, 'f' );
});
