/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlanhf from './../lib/strided.js';
import ztrttf from './../../ztrttf/lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlanhf.jsonl' );
const rawLines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

const normMap = {
	'max': 'max',
	'one': 'one-norm',
	'inf': 'inf-norm',
	'frob': 'frobenius'
};
const transrMap = {
	'N': 'no-transpose',
	'C': 'conjugate-transpose'
};
const uploMap = {
	'U': 'upper',
	'L': 'lower'
};

/**
* Parses a zlanhf fixture name into routine arguments.
* Patterns:
*   zlanhf_n0
*   zlanhf_n1
*   zlanhf_<N>_<transr><uplo>_<norm> e.g. zlanhf_5_NU_max
*
* @private
* @param {string} name - fixture name
* @returns {Object} { N, transr, uplo, norm, key }
*/
function parseName( name ) {
	const parts = name.split( '_' ); // ['zlanhf', ...]
	const rest = parts.slice( 1 );

	if ( rest[ 0 ] === 'n0' ) {
		return {
			'N': 0,
			'transr': 'no-transpose',
			'uplo': 'upper',
			'norm': 'max',
			'key': 'n0'
		};
	}
	if ( rest[ 0 ] === 'n1' ) {
		return {
			'N': 1,
			'transr': 'no-transpose',
			'uplo': 'upper',
			'norm': 'max',
			'key': 'n1'
		};
	}

	// rest = [<N>, <TU>, <norm>]
	const N = parseInt( rest[ 0 ], 10 );
	const transr = transrMap[ rest[ 1 ].charAt( 0 ) ];
	const uplo = uploMap[ rest[ 1 ].charAt( 1 ) ];
	const norm = normMap[ rest[ 2 ] ];
	const key = rest[ 0 ] + '_' + rest[ 1 ];

	return { 'N': N, 'transr': transr, 'uplo': uplo, 'norm': norm, 'key': key };
}

// Carry rfp data across fixtures sharing the same key prefix.
// As we iterate through FIXTURES in order, when a fixture has `rfp`,
// We cache it under its key; subsequent fixtures with the same key
// Reuse the cached rfp.
const RFP_BY_KEY = {};

FIXTURES.forEach( function buildEntry( fx ) {
	const args = parseName( fx.name );
	if ( fx.rfp ) {
		RFP_BY_KEY[ args.key ] = fx.rfp;
	}
	fx._args = args;
	fx._rfp = fx.rfp || RFP_BY_KEY[ args.key ];
});


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlanhf, 'function', 'main export is a function' );
});

FIXTURES.forEach( function build( fx ) {
	test( 'zlanhf: ' + fx.name, function t() {
		const args = fx._args;
		const N = args.N;
		const rfp = fx._rfp;
		let A;

		if ( N === 0 ) {
			A = new Complex128Array( 0 );
		} else {
			assert.ok( rfp, 'fixture ' + fx.name + ' has no rfp data (carry failed)' );

			// Rfp is a flat real-imag pair sequence of length 2 * N*(N+1)/2.
			A = new Complex128Array( new Float64Array( rfp ).buffer );
		}
		const WORK = new Float64Array( Math.max( N, 1 ) );

		const result = zlanhf( args.norm, args.transr, args.uplo, N, A, 1, 0, WORK, 1, 0 );
		assert.strictEqual( result, fx.result, fx.name );
	});
});

test( 'zlanhf: norms of a matrix scaled by 2^-600 and 2^600 are the unscaled norms times the scale (ticket 0142)', function t() {
	// Every off-diagonal entry has nonzero real and imaginary parts of order one, so squaring a part of the scaled entries underflows (2^-1200) or overflows (2^1200); |a(i,j)| must be computed as a scaled modulus, like Fortran's ABS:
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

	// Hermitian matrix (real diagonal, conjugate-symmetric off-diagonals), stored in full (column-major):
	for ( u = 0; u < UPLOS.length; u++ ) {
		v = [];
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				re = 1.5 + Math.min( i, j ) - ( 0.25 * Math.max( i, j ) );
				im = ( i === j ) ? 0.0 : ( ( i < j ) ? 1.0 : -1.0 ) * ( 0.5 + ( 0.125 * Math.min( i, j ) ) + ( 0.375 * Math.max( i, j ) ) );
				v.push( re, im );
			}
		}
		for ( tr = 0; tr < TRANSRS.length; tr++ ) {
			for ( nm = 0; nm < NORMS.length; nm++ ) {
				A = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
				ztrttf( TRANSRS[ tr ], UPLOS[ u ], N, new Complex128Array( v ), 1, N, 0, A, 1, 0 );
				ref = zlanhf( NORMS[ nm ], TRANSRS[ tr ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
				assert.ok( ref > 0.0, 'nonzero norm' );
				for ( si = 0; si < SCALES.length; si++ ) {
					scaled = v.map( function scale( x ) {
						return x * SCALES[ si ];
					});
					A = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
					ztrttf( TRANSRS[ tr ], UPLOS[ u ], N, new Complex128Array( scaled ), 1, N, 0, A, 1, 0 );
					got = zlanhf( NORMS[ nm ], TRANSRS[ tr ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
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

test( 'zlanhf: A at strideA = 2 and offsetA = 3, with NaN between its elements, gives the norm of unit stride bit for bit', function t() {
	const norms = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];
	const transrs = [ 'no-transpose', 'conjugate-transpose' ];
	const uplos = [ 'upper', 'lower' ];
	let expected;
	let actual;
	let nt;
	let N;
	let i;
	for ( N = 1; N <= 7; N++ ) {
		const nt0 = ( N * ( N + 1 ) ) / 2;
		const A1 = new Complex128Array( nt0 );
		const a1 = new Float64Array( A1.buffer );
		for ( i = 0; i < 2 * nt0; i++ ) {
			a1[ i ] = ( ( ( i * 7 ) % 11 ) - 5 ) / 3;
		}
		const A2 = new Complex128Array( 3 + ( 2 * nt0 ) );
		const a2 = new Float64Array( A2.buffer );
		a2.fill( NaN );
		for ( i = 0; i < nt0; i++ ) {
			a2[ 2 * ( 3 + ( 2 * i ) ) ] = a1[ 2 * i ];
			a2[ ( 2 * ( 3 + ( 2 * i ) ) ) + 1 ] = a1[ ( 2 * i ) + 1 ];
		}
		for ( nt of norms ) {
			transrs.forEach( function each( tr ) {
				uplos.forEach( function each2( u ) {
					expected = zlanhf( nt, tr, u, N, A1, 1, 0, new Float64Array( N ), 1, 0 );
					actual = zlanhf( nt, tr, u, N, A2, 2, 3, new Float64Array( N ), 1, 0 );
					assert.ok( Object.is( actual, expected ), nt + ' ' + tr + ' ' + u + ' N=' + N + ': ' + actual + ', expected ' + expected );
				});
			});
		}
	}
});
