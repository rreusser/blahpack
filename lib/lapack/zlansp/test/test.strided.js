/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlansp from './../lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlansp.jsonl' );
const rawLines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// MATRIX DATA (mirrors test/fortran/test_zlansp.f90) //

// Each entry is a flat real-imag pair sequence representing the packed AP array.

// 3x3 complex symmetric, upper packed:

// (2,1),(1,2),(5,-1),(3,-1),(2,1),(4,2)
const DATA_3x3_U = [
	2.0, 1.0, 1.0, 2.0, 5.0, -1.0, 3.0, -1.0, 2.0, 1.0, 4.0, 2.0
];

// 3x3 complex symmetric, lower packed:

// (2,1),(1,2),(3,-1),(5,-1),(2,1),(4,2)
const DATA_3x3_L = [
	2.0, 1.0, 1.0, 2.0, 3.0, -1.0, 5.0, -1.0, 2.0, 1.0, 4.0, 2.0
];

// 4x4 complex symmetric, upper:

// (2,1),(1,2),(5,-1),(3,-1),(2,1),(4,2),(0.5,0.5),(1,-2),(3,0),(6,-3)
const DATA_4x4_U = [
	2.0, 1.0, 1.0, 2.0, 5.0, -1.0, 3.0, -1.0, 2.0, 1.0, 4.0, 2.0,
	0.5, 0.5, 1.0, -2.0, 3.0, 0.0, 6.0, -3.0
];

// 4x4 complex symmetric, lower:

// (2,1),(1,2),(3,-1),(0.5,0.5),(5,-1),(2,1),(1,-2),(4,2),(3,0),(6,-3)
const DATA_4x4_L = [
	2.0, 1.0, 1.0, 2.0, 3.0, -1.0, 0.5, 0.5, 5.0, -1.0, 2.0, 1.0,
	1.0, -2.0, 4.0, 2.0, 3.0, 0.0, 6.0, -3.0
];

// 1x1: (3.0, 4.0)
const DATA_1x1 = [ 3.0, 4.0 ];


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s (rel err %s)', msg, expected, actual, relErr ) );
}

function makeAP( flat ) {
	const buf = new Float64Array( flat );
	return new Complex128Array( buf.buffer );
}

const normMap = {
	'max': 'max',
	'one': 'one-norm',
	'inf': 'inf-norm',
	'frob': 'frobenius'
};
const uploMap = {
	'U': 'upper',
	'L': 'lower'
};

/**
* Parses a zlansp fixture name into routine arguments.
* Patterns:
*   zlansp_3x3_max_U, zlansp_4x4_frob_L
*   zlansp_n0
*   zlansp_1x1_max, zlansp_1x1_one, ...
*
* @private
* @param {string} name - fixture name
* @returns {Object} { N, uplo, norm, data }
*/
function parseName( name ) {
	const parts = name.split( '_' );
	const sizePart = parts[ 1 ];
	let uplo, data, N;

	if ( sizePart === 'n0' ) {
		return { 'N': 0, 'uplo': 'upper', 'norm': 'max', 'data': []};
	}

	const norm = normMap[ parts[ 2 ] ];

	if ( sizePart === '3x3' ) {
		N = 3;
		uplo = uploMap[ parts[ 3 ] ];
		data = ( uplo === 'upper' ) ? DATA_3x3_U : DATA_3x3_L;
	} else if ( sizePart === '4x4' ) {
		N = 4;
		uplo = uploMap[ parts[ 3 ] ];
		data = ( uplo === 'upper' ) ? DATA_4x4_U : DATA_4x4_L;
	} else if ( sizePart === '1x1' ) {
		N = 1;
		uplo = 'upper';
		data = DATA_1x1;
	} else {
		throw new Error( 'unrecognized fixture: ' + name );
	}

	return { 'N': N, 'uplo': uplo, 'norm': norm, 'data': data };
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlansp, 'function', 'main export is a function' );
});

FIXTURES.forEach( function build( fx ) {
	test( 'zlansp: ' + fx.name, function t() {
		const args = parseName( fx.name );
		const AP = ( args.N === 0 ) ? new Complex128Array( 0 ) : makeAP( args.data );
		const WORK = new Float64Array( Math.max( args.N, 1 ) );
		const result = zlansp( args.norm, args.uplo, args.N, AP, 1, 0, WORK, 1, 0 );
		assertClose( result, fx.result, 1e-12, fx.name );
	});
});

test( 'zlansp: norms of a matrix scaled by 2^-600 and 2^600 are the unscaled norms times the scale (ticket 0142)', function t() {
	// Every entry has nonzero real and imaginary parts of order one, so squaring a part of the scaled entries underflows (2^-1200) or overflows (2^1200); |a(i,j)| must be computed as a scaled modulus, like Fortran's ABS:
	const SCALES = [ Math.pow( 2.0, -600 ), Math.pow( 2.0, 600 ) ];
	const NORMS = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];
	const UPLOS = [ 'upper', 'lower' ];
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

	// symmetric matrix, stored as the packed triangle selected by uplo:
	for ( u = 0; u < UPLOS.length; u++ ) {
		v = [];
		for ( j = 0; j < N; j++ ) {
			for ( i = ( UPLOS[ u ] === 'upper' ) ? 0 : j; i < ( ( UPLOS[ u ] === 'upper' ) ? j + 1 : N ); i++ ) {
				re = 1.5 + Math.min( i, j ) - ( 0.25 * Math.max( i, j ) );
				im = 0.5 + ( 0.125 * Math.min( i, j ) ) + ( 0.375 * Math.max( i, j ) );
				v.push( re, im );
			}
		}
		for ( nm = 0; nm < NORMS.length; nm++ ) {
			A = new Complex128Array( v );
			ref = zlansp( NORMS[ nm ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
			assert.ok( ref > 0.0, 'nonzero norm' );
			for ( si = 0; si < SCALES.length; si++ ) {
				scaled = v.map( function scale( x ) {
					return x * SCALES[ si ];
				});
				A = new Complex128Array( scaled );
				got = zlansp( NORMS[ nm ], UPLOS[ u ], N, A, 1, 0, new Float64Array( N ), 1, 0 );
				msg = NORMS[ nm ] + ', ' + UPLOS[ u ] + ', scale 2^' + ( ( si === 0 ) ? '-600' : '600' );
				if ( NORMS[ nm ] === 'frobenius' ) {
					assert.ok( Math.abs( got - ( ref * SCALES[ si ] ) ) <= 1e-15 * ref * SCALES[ si ], msg + ': expected ' + ( ref * SCALES[ si ] ) + ', got ' + got );
				} else {
					assert.strictEqual( got, ref * SCALES[ si ], msg );
				}
			}
		}
	}
});
