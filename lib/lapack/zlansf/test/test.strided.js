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
import battery from './fixtures/battery.json' with { type: 'json' };


// VARIABLES //

const NORMS = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];



// FUNCTIONS //

/**
* Builds the dense N-by-N complex symmetric matrix (column-major) of a one-norm battery case, as `build_battery_matrix` in test/fortran/test_zlansf.f90 does: small entries everywhere, 12 - 9i at (p,q) and (q,p), and 8 added to the real part of the diagonal entry of column b (1-based; none when b is 0).
*
* @private
* @param {integer} N - order
* @param {integer} p - row of the dominant entry (1-based)
* @param {integer} q - column of the dominant entry (1-based)
* @param {integer} b - column whose diagonal is boosted (1-based), or 0
* @returns {Complex128Array} dense symmetric matrix
*/
function batteryMatrix( N, p, q, b ) {
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let re;
	let im;
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= j; i++ ) {
			if ( i === j ) {
				re = 0.03125 * ( ( ( 3 * i ) % 7 ) + 1 );
				im = 0.015625 * ( i % 3 );
			} else {
				re = 0.0625 * ( ( ( ( 5 * i ) + ( 3 * j ) ) % 13 ) + 1 ) * ( ( ( i + j ) % 2 === 0 ) ? 1.0 : -1.0 );
				im = 0.03125 * ( ( ( 2 * i ) + ( 7 * j ) ) % 11 );
			}
			v[ 2 * ( ( i - 1 ) + ( ( j - 1 ) * N ) ) ] = re;
			v[ ( 2 * ( ( i - 1 ) + ( ( j - 1 ) * N ) ) ) + 1 ] = im;
			v[ 2 * ( ( j - 1 ) + ( ( i - 1 ) * N ) ) ] = re;
			v[ ( 2 * ( ( j - 1 ) + ( ( i - 1 ) * N ) ) ) + 1 ] = im;
		}
	}
	v[ 2 * ( ( p - 1 ) + ( ( q - 1 ) * N ) ) ] = 12.0;
	v[ ( 2 * ( ( p - 1 ) + ( ( q - 1 ) * N ) ) ) + 1 ] = -9.0;
	v[ 2 * ( ( q - 1 ) + ( ( p - 1 ) * N ) ) ] = 12.0;
	v[ ( 2 * ( ( q - 1 ) + ( ( p - 1 ) * N ) ) ) + 1 ] = -9.0;
	if ( b > 0 ) {
		v[ 2 * ( ( b - 1 ) + ( ( b - 1 ) * N ) ) ] += 8.0;
	}
	return A;
}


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

test( 'zlansf: one-norm battery, each column in turn holding the largest sum (N=3..6, all transr/uplo; reference ZLANSY on the dense matrix)', function t() {
	// `fixtures/battery.json`: cases from test_battery in test/fortran/test_zlansf.f90 (ZLANSF is not in reference LAPACK, so the reference is ZLANSY on the dense matrix). Each case gives N, p, q, b, TRANSR, UPLO and the one-norm of batteryMatrix( N, p, q, b ). Every WORK accumulation of every layout then decides the result in some case, as the maximum over columns hides a wrong sum only in a column that is not the largest:
	const transrs = {
		'N': 'no-transpose',
		'C': 'conjugate-transpose'
	};
	const uplos = {
		'L': 'lower',
		'U': 'upper'
	};
	let actual;
	let ARF;
	let tc;
	let k;
	assert.strictEqual( battery.length, 344, 'battery size' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		ARF = new Complex128Array( ( tc.N * ( tc.N + 1 ) ) / 2 );
		ztrttf( transrs[ tc.transr ], uplos[ tc.uplo ], tc.N, batteryMatrix( tc.N, tc.p, tc.q, tc.b ), 1, tc.N, 0, ARF, 1, 0 );
		actual = zlansf( 'one-norm', transrs[ tc.transr ], uplos[ tc.uplo ], tc.N, ARF, 1, 0, new Float64Array( tc.N ), 1, 0 );
		assert.ok( Math.abs( actual - tc.result ) <= 1e-15 * tc.result, tc.name + ' one-norm: expected ' + tc.result + ', got ' + actual );
		actual = zlansf( 'inf-norm', transrs[ tc.transr ], uplos[ tc.uplo ], tc.N, ARF, 1, 0, new Float64Array( tc.N ), 1, 0 );
		assert.ok( Math.abs( actual - tc.result ) <= 1e-15 * tc.result, tc.name + ' inf-norm: expected ' + tc.result + ', got ' + actual );
	}
});
