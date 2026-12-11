/* eslint-disable max-len */
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgehrd from './../lib/strided.js';

import full4x4 from './fixtures/4x4_full.json' with { type: 'json' };
import full5x5 from './fixtures/5x5_full.json' with { type: 'json' };
import full6x6 from './fixtures/6x6_full.json' with { type: 'json' };
import full8x8 from './fixtures/8x8_full.json' with { type: 'json' };
import partial4x4 from './fixtures/4x4_partial_ilo2_ihi3.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };
import nTwo from './fixtures/n_two.json' with { type: 'json' };

const fixtures = {
	'4x4_full': full4x4,
	'5x5_full': full5x5,
	'6x6_full': full6x6,
	'8x8_full': full8x8,
	'4x4_partial_ilo2_ihi3': partial4x4,
	'n_one': nOne,
	'n_two': nTwo
};
const NBMAX = 64;
function assertArrayClose( actual, expected, tol, msg ) {
	let diff, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		diff = Math.abs( actual[ i ] - expected[ i ] );
		if ( !( diff <= tol || diff / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ) <= tol ) ) {
			assert.fail( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] + ' (diff=' + diff + ')' );
		}
	}
}
function runTest( name, N, ilo, ihi, inputA ) {
	const tc = fixtures[ name ];
	const A = new Complex128Array( N * N ); const av = reinterpret( A, 0 ); av.set( inputA );
	const TAU = new Complex128Array( Math.max( 1, N - 1 ) );
	const WORK = new Complex128Array( Math.max( 1, N * 32 + ( NBMAX + 1 ) * NBMAX ) );
	const info = zgehrd(N, ilo, ihi, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO, 'INFO' );
	assertArrayClose( av, new Float64Array( tc.A ), 1e-13, 'A' );
	if ( tc.TAU ) {
		const tv = reinterpret( TAU, 0 );
		const tauSlice = new Float64Array( tc.TAU.length );
		for ( let i = 0; i < tc.TAU.length; i++ ) { tauSlice[ i ] = tv[ i ]; }
		assertArrayClose( tauSlice, new Float64Array( tc.TAU ), 1e-13, 'TAU' );
	}
}
test( 'zgehrd: 4x4', function () { runTest( '4x4_full', 4, 0, 3, new Float64Array([ 1,0.5, 5,-0.5, 9,1, 13,-1, 2,-1, 6,1, 10,0, 14,2, 3,0, 7,-2, 11,1, 15,0.5, 4,1, 8,0, 12,-1, 16,0 ]) ); });
test( 'zgehrd: 6x6', function () { runTest( '6x6_full', 6, 0, 5, new Float64Array([ 1,0, 7,1, 13,-1, 19,0, 25,0.5, 31,-1, 2,1, 8,0, 14,0.5, 20,-1, 26,0, 32,1, 3,-1, 9,0, 15,0, 21,1, 27,-0.5, 33,0, 4,0.5, 10,-1, 16,0, 22,0, 28,1, 34,-0.5, 5,0, 11,1, 17,-1, 23,0, 29,0, 35,0.5, 6,-0.5, 12,0, 18,0.5, 24,-1, 30,0, 36,0 ]) ); });
test( 'zgehrd: partial', function () { runTest( '4x4_partial_ilo2_ihi3', 4, 1, 2, new Float64Array([ 1,0, 0,0, 0,0, 0,0, 2,0, 5,1, 8,-0.5, 0,0, 3,0, 6,-1, 9,0, 0,0, 4,0, 7,0, 10,1, 11,0 ]) ); });
test( 'zgehrd: n1', function () {
	const tc = nOne;
	const A = new Complex128Array( 1 );
	const av = reinterpret( A, 0 );
	av[ 0 ] = 42.0; av[ 1 ] = 3.0;
	const TAU = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const info = zgehrd(1, 0, 0, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.INFO ); assertArrayClose( av, new Float64Array( tc.A ), 1e-14, 'A' );
});
test( 'zgehrd: n2', function () { runTest( 'n_two', 2, 0, 1, new Float64Array([ 3,1, 4,-2, 1,-1, 2,0.5 ]) ); });
test( 'zgehrd: 8x8', function () {
	const N = 8;
	const inputA = new Float64Array( 2*N*N );
	for ( let idx = 1; idx <= N*N; idx++ ) { inputA[(idx-1)*2] = idx; inputA[(idx-1)*2+1] = ((idx*7+3)%11 - 5)*0.5; }
	runTest( '8x8_full', 8, 0, 7, inputA );
});
test( 'zgehrd: 140x140 blocked', function () {
	const N = 140;
	const inputA = new Float64Array( 2*N*N );
	for ( let idx = 1; idx <= N*N; idx++ ) { inputA[(idx-1)*2] = ((idx*13+7)%97)/10.0; inputA[(idx-1)*2+1] = ((idx*7+3)%53-26)/20.0; }
	const A1 = new Complex128Array( N*N ); const av1 = reinterpret( A1, 0 ); av1.set( inputA );
	const TAU1 = new Complex128Array( N-1 );
	const WORK1 = new Complex128Array( N*32 + (NBMAX+1)*NBMAX );
	const info = zgehrd(N, 0, N - 1, A1, 1, N, 0, TAU1, 1, 0, WORK1, 1, 0 );
	assert.equal( info, 0, 'INFO' );
	// Verify result is upper Hessenberg (zero below first subdiagonal)
	let maxSubDiag = 0;
	let i, j, d;
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			d = Math.sqrt( av1[2*(j*N+i)]*av1[2*(j*N+i)] + av1[2*(j*N+i)+1]*av1[2*(j*N+i)+1] );
			if ( i <= j + 2 && d > maxSubDiag ) { maxSubDiag = d; }
			// Below first subdiag should store reflector vectors, not zeros,
			// so we only check the Hessenberg structure implicitly via trace/norm
		}
	}
	// Verify trace preservation (sum of diagonal = sum of eigenvalues)
	let trOrigR = 0, trOrigI = 0, trHessR = 0, trHessI = 0;
	for ( i = 0; i < N; i++ ) {
		trOrigR += inputA[2*(i*N+i)]; trOrigI += inputA[2*(i*N+i)+1];
		trHessR += av1[2*(i*N+i)]; trHessI += av1[2*(i*N+i)+1];
	}
	const trDiff = Math.sqrt( (trOrigR-trHessR)*(trOrigR-trHessR) + (trOrigI-trHessI)*(trOrigI-trHessI) );
	assert.ok( trDiff < 1e-10, 'trace preserved: diff=' + trDiff );
	// Verify Frobenius norm of Hessenberg part is preserved
	// H = Q^H * A * Q, so ||H||_F = ||A||_F for unitary Q
	let normOrigSq = 0, normHessSq = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			normOrigSq += inputA[2*(j*N+i)]*inputA[2*(j*N+i)] + inputA[2*(j*N+i)+1]*inputA[2*(j*N+i)+1];
		}
		// Hessenberg part: rows 0..min(j+1,N-1) for column j
		for ( i = 0; i <= Math.min( j+1, N-1 ); i++ ) {
			normHessSq += av1[2*(j*N+i)]*av1[2*(j*N+i)] + av1[2*(j*N+i)+1]*av1[2*(j*N+i)+1];
		}
	}
	const normOrig = Math.sqrt( normOrigSq );
	const normHess = Math.sqrt( normHessSq );
	const normDiff = Math.abs( normOrig - normHess ) / normOrig;
	assert.ok( normDiff < 1e-10, 'Frobenius norm of Hessenberg preserved: relDiff=' + normDiff );
});
test( 'zgehrd: 5x5', function () { runTest( '5x5_full', 5, 0, 4, new Float64Array([ 2,1, 1,0.5, 3,-1, 1,0, 4,1, 1,-0.5, 4,0, 1,1, 2,-0.5, 1,0, 3,0, 1,-1, 5,0.5, 1,0, 2,1, 1,1, 2,0, 1,-0.5, 6,1, 1,0.5, 4,-1, 1,0.5, 2,0, 1,-1, 7,0 ]) ); });

test( 'zgehrd: N=0 (quick return, ilo=0, ihi=-1) returns 0 and leaves A, TAU and WORK untouched', function t() {
	const A = new Complex128Array( [ NaN, NaN ] );
	const TAU = new Complex128Array( [ NaN, NaN ] );
	const WORK = new Complex128Array( [ NaN, NaN ] );
	const info = zgehrd( 0, 0, -1, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.strictEqual( info, 0, 'returns expected value' );
	assert.ok( Number.isNaN( reinterpret( A, 0 )[ 0 ] ) && Number.isNaN( reinterpret( A, 0 )[ 1 ] ), 'A untouched' );
	assert.ok( Number.isNaN( reinterpret( TAU, 0 )[ 0 ] ) && Number.isNaN( reinterpret( TAU, 0 )[ 1 ] ), 'TAU untouched' );
	assert.ok( Number.isNaN( reinterpret( WORK, 0 )[ 0 ] ) && Number.isNaN( reinterpret( WORK, 0 )[ 1 ] ), 'WORK untouched' );
});

function runN( N, lwork ) {
	const A = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const TAU = new Complex128Array( N - 1 );
	let i;
	for ( i = 0; i < 2 * N * N; i++ ) {
		av[ i ] = Math.sin( ( 0.37 * i * i ) + 1.3 );
	}
	const info = zgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, new Complex128Array( lwork ), 1, 0 );
	assert.equal( info, 0, 'INFO' );
	return {
		'A': new Float64Array( av ),
		'TAU': new Float64Array( reinterpret( TAU, 0 ) )
	};
}
test( 'zgehrd: N=140 with WORK of the reference minimum max(1,N) matches the optimum (unblocked fallback)', function t() {
	const N = 140;
	const opt = runN( N, ( N * 32 ) + 4160 );
	const lo = runN( N, N );
	assertArrayClose( lo.A, opt.A, 1e-10, 'A' );
	assertArrayClose( lo.TAU, opt.TAU, 1e-10, 'TAU' );
});
test( 'zgehrd: N=160 with WORK for a shrunk block size NB=8 matches the optimum', function t() {
	const N = 160;
	const opt = runN( N, ( N * 32 ) + 4160 );
	const mid = runN( N, ( N * 8 ) + 4160 );
	// The entries of H are sensitive at this size: the paths differ by rounding amplified by the conditioning.
	assertArrayClose( mid.A, opt.A, 1e-8, 'A' );
	assertArrayClose( mid.TAU, opt.TAU, 1e-8, 'TAU' );
});
test( 'zgehrd: throws when WORK is one element below the minimum max(1,N)', function t() {
	const N = 70;
	assert.throws( function throws() {
		zgehrd( N, 0, N - 1, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N - 1 ), 1, 0, new Complex128Array( N - 1 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zgehrd( N, 0, N - 1, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N - 1 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'zgehrd: N=40 (between the old crossover 32 and ILAENV\'s NX = 128) runs unblocked, as the reference does, leaving WORK past N untouched', function t() {
	const N = 40;
	const lwork = ( N * 32 ) + 4160;
	const A = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const TAU = new Complex128Array( N - 1 );
	const WORK = new Complex128Array( lwork );
	const wv = reinterpret( WORK, 0 );
	let i;
	for ( i = 0; i < 2 * N * N; i++ ) {
		av[ i ] = Math.sin( ( 0.37 * i * i ) + 1.3 );
	}
	wv.fill( NaN );
	zgehrd( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
	for ( i = 2 * N; i < 2 * lwork; i++ ) {
		assert.ok( Number.isNaN( wv[ i ] ), 'WORK[' + i + '] untouched' );
	}
});
