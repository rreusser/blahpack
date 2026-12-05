/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlansfIndex from './../lib/index.js';
import zlansf from './../lib/strided.js';
import base from './../lib/base.js';
import ztrttf from './../../ztrttf/lib/strided.js';


// VARIABLES //

const NORMS = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlansfIndex, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zlansfIndex.strided, 'function', 'has strided method' );
});

/**
* Returns `|a(i,j)|` of a test complex symmetric matrix.
*
* @private
* @param {integer} i - row index
* @param {integer} j - column index
* @returns {Array} real and imaginary parts
*/
function entry( i, j ) {
	const p = Math.min( i, j );
	const q = Math.max( i, j );
	return [ 1.0 + p - ( 0.5 * q ) + ( 0.125 * p * q ), ( 0.25 * q ) - ( 0.75 * p ) + ( ( p === q ) ? 0.5 : 0.0 ) ];
}

test( 'zlansf: matches the dense norms of a complex symmetric matrix for every RFP layout', function t() {
	let expected;
	let colsum;
	let ARF;
	let WORK;
	let norm;
	let full;
	let Fv;
	let tr;
	let up;
	let nm;
	let N;
	let e;
	let a;
	let i;
	let j;

	for ( N = 2; N <= 7; N++ ) {
		full = new Complex128Array( N * N );
		Fv = reinterpret( full, 0 );
		expected = {
			'max': 0.0,
			'one-norm': 0.0,
			'inf-norm': 0.0,
			'frobenius': 0.0
		};
		for ( j = 0; j < N; j++ ) {
			colsum = 0.0;
			for ( i = 0; i < N; i++ ) {
				e = entry( i, j );
				Fv[ ( ( j * N ) + i ) * 2 ] = e[ 0 ];
				Fv[ ( ( ( j * N ) + i ) * 2 ) + 1 ] = e[ 1 ];
				a = Math.sqrt( ( e[ 0 ] * e[ 0 ] ) + ( e[ 1 ] * e[ 1 ] ) );
				colsum += a;
				expected.max = Math.max( expected.max, a );
				expected.frobenius += a * a;
			}
			expected[ 'one-norm' ] = Math.max( expected[ 'one-norm' ], colsum );
		}
		expected[ 'inf-norm' ] = expected[ 'one-norm' ];
		expected.frobenius = Math.sqrt( expected.frobenius );
		for ( tr = 0; tr < 2; tr++ ) {
			for ( up = 0; up < 2; up++ ) {
				ARF = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
				ztrttf( ( tr ) ? 'conjugate-transpose' : 'no-transpose', ( up ) ? 'upper' : 'lower', N, full, 1, N, 0, ARF, 1, 0 );
				for ( nm = 0; nm < NORMS.length; nm++ ) {
					norm = NORMS[ nm ];
					WORK = new Float64Array( N );
					a = zlansf( norm, ( tr ) ? 'conjugate-transpose' : 'no-transpose', ( up ) ? 'upper' : 'lower', N, ARF, 1, 0, WORK, 1, 0 );
					assert.ok( Math.abs( a - expected[ norm ] ) <= 1e-13 * expected[ norm ], 'N=' + N + ' transr=' + tr + ' upper=' + up + ' ' + norm + ': expected ' + expected[ norm ] + ', got ' + a );
				}
			}
		}
	}
});

test( 'zlansf: N=0 returns zero for every norm', function t() {
	const ARF = new Complex128Array( 1 );
	let nm;
	for ( nm = 0; nm < NORMS.length; nm++ ) {
		assert.strictEqual( zlansf( NORMS[ nm ], 'no-transpose', 'upper', 0, ARF, 1, 0, new Float64Array( 1 ), 1, 0 ), 0.0, NORMS[ nm ] );
	}
});

test( 'zlansf: N=1 returns the modulus of the single entry for every norm, transr and uplo (honoring offsetA)', function t() {
	// The entry at complex offset 1 is 3 - 4i, so every norm of the 1x1 matrix is 5:
	const ARF = new Complex128Array( [ 100.0, 100.0, 3.0, -4.0 ] );
	let nm;
	let tr;
	let up;
	for ( nm = 0; nm < NORMS.length; nm++ ) {
		for ( tr = 0; tr < 2; tr++ ) {
			for ( up = 0; up < 2; up++ ) {
				assert.strictEqual( zlansf( NORMS[ nm ], ( tr ) ? 'conjugate-transpose' : 'no-transpose', ( up ) ? 'upper' : 'lower', 1, ARF, 1, 1, new Float64Array( 1 ), 1, 0 ), 5.0, NORMS[ nm ] );
			}
		}
	}
});

test( 'zlansf: an unrecognized norm throws; base.js returns zero, as the reference does (ticket 0092)', function t() {
	const ARF = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	const WORK = new Float64Array( 2 );
	assert.strictEqual( base( 'not-a-norm', 'no-transpose', 'upper', 2, ARF, 1, 0, WORK, 1, 0 ), 0.0, 'base.js returns 0, as the reference does' );
	assert.throws( function throws() {
		zlansf( 'not-a-norm', 'no-transpose', 'upper', 2, ARF, 1, 0, WORK, 1, 0 );
	}, TypeError );
	assert.ok( zlansf( 'max', 'no-transpose', 'upper', 2, ARF, 1, 0, WORK, 1, 0 ) > 0.0, 'the matrix itself is nonzero' );
	assert.deepStrictEqual( Array.from( WORK ), [ 0.0, 0.0 ], 'WORK untouched' );
});

test( 'zlansf: norms of a matrix scaled by 2^-600 and 2^600 are the unscaled norms times the scale (ticket 0142)', function t() {
	// Every entry has nonzero real and imaginary parts of order one, so squaring a part of the scaled entries underflows (2^-1200) or overflows (2^1200); |a(i,j)| must be computed as a scaled modulus, like Fortran's ABS:
	const SCALES = [ Math.pow( 2.0, -600 ), Math.pow( 2.0, 600 ) ];
	const NORMS = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];
	const UPLOS = [ 'upper', 'lower' ];
	const TRANSRS = [ 'no-transpose', 'conjugate-transpose' ];
	const N = 4;
	let scaled;
	let ref;
	let got;
	let msg;
	let nm;
	let re;
	let im;
	let si;
	let A;
	let i;
	let j;
	let u;
	let v;
	let tr;

	// symmetric matrix, stored in full (column-major):
	for ( u = 0; u < UPLOS.length; u++ ) {
		v = [];
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				re = 1.5 + Math.min( i, j ) - ( 0.25 * Math.max( i, j ) );
				im = 0.5 + ( 0.125 * Math.min( i, j ) ) + ( 0.375 * Math.max( i, j ) );
				v.push( re, im );
			}
		}
		for ( tr = 0; tr < TRANSRS.length; tr++ ) {
			for ( nm = 0; nm < NORMS.length; nm++ ) {
				A = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
				ztrttf( TRANSRS[ tr ], UPLOS[ u ], N, new Complex128Array( v ), 1, N, 0, A, 1, 0 );
				ref = zlansf( NORMS[ nm ], TRANSRS[ tr ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
				assert.ok( ref > 0.0, 'nonzero norm' );
				for ( si = 0; si < SCALES.length; si++ ) {
					scaled = v.map( function scale( x ) {
						return x * SCALES[ si ];
					});
					A = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
					ztrttf( TRANSRS[ tr ], UPLOS[ u ], N, new Complex128Array( scaled ), 1, N, 0, A, 1, 0 );
					got = zlansf( NORMS[ nm ], TRANSRS[ tr ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
					msg = NORMS[ nm ] + ', ' + TRANSRS[ tr ] + ', ' + UPLOS[ u ] + ', scale 2^' + ( ( si === 0 ) ? '-600' : '600' );
					if ( NORMS[ nm ] === 'frobenius' ) {
						assert.ok( Math.abs( got - ( ref * SCALES[ si ] ) ) <= 1e-15 * ref * SCALES[ si ], msg + ': expected ' + ( ref * SCALES[ si ] ) + ', got ' + got );
					} else {
						assert.strictEqual( got, ref * SCALES[ si ], msg );
					}
				}
			}
		}
	}
});
