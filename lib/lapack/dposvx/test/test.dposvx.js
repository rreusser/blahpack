/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dposvx from './../lib/dposvx.js';
import strided from './../lib/strided.js';


// FIXTURES //

import bad_scale_zero from './fixtures/bad_scale_zero.json' with { type: 'json' };


// FUNCTIONS //

/**
* Returns a fresh set of arguments for a 3x3 SPD system with two right-hand sides (column-major).
*
* @private
* @returns {Object} arguments
*/
function system() {
	return {
		'A': new Float64Array( [ 4.0, 2.0, 0.0, 2.0, 5.0, 1.0, 0.0, 1.0, 3.0 ] ),
		'AF': new Float64Array( 9 ),
		'B': new Float64Array( [ 6.0, 8.0, 4.0, 2.0, -1.0, 5.0 ] ),
		'X': new Float64Array( 6 ),
		's': new Float64Array( 3 ),
		'rcond': new Float64Array( 1 ),
		'FERR': new Float64Array( 2 ),
		'BERR': new Float64Array( 2 )
	};
}

/**
* Calls the wrapper with valid arguments, overriding selected ones.
*
* @private
* @param {Object} o - overrides
* @returns {integer} status code
*/
function call( o ) {
	const a = system();
	const v = Object.assign( {
		'order': 'column-major',
		'fact': 'not-factored',
		'uplo': 'upper',
		'N': 3,
		'nrhs': 2,
		'LDA': 3,
		'equed': 'none'
	}, o );
	return dposvx( v.order, v.fact, v.uplo, v.N, v.nrhs, a.A, v.LDA, a.AF, 3, [ v.equed ], a.s, 1, a.B, 3, a.X, 3, a.rcond, a.FERR, 1, a.BERR, 1, null, null ); // eslint-disable-line max-len
}


// TESTS //

test( 'dposvx is a function', function t() {
	assert.strictEqual( typeof dposvx, 'function', 'is a function' );
});

test( 'dposvx has expected arity', function t() {
	assert.strictEqual( dposvx.length, 23, 'has expected arity' );
});

test( 'dposvx throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		call( { 'order': 'invalid' } );
	}, TypeError );
});

test( 'dposvx throws TypeError for invalid fact', function t() {
	assert.throws( function throws() {
		call( { 'fact': 'invalid' } );
	}, TypeError );
});

test( 'dposvx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		call( { 'uplo': 'invalid' } );
	}, TypeError );
});

test( 'dposvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		call( { 'N': -1 } );
	}, RangeError );
});

test( 'dposvx throws RangeError for negative nrhs', function t() {
	assert.throws( function throws() {
		call( { 'nrhs': -1 } );
	}, RangeError );
});

test( 'dposvx throws RangeError for too-small LDA', function t() {
	assert.throws( function throws() {
		call( { 'LDA': 2 } );
	}, RangeError );
});

test( 'dposvx throws TypeError for invalid equed when fact is factored', function t() {
	assert.throws( function throws() {
		call( { 'fact': 'factored', 'equed': 'invalid' } );
	}, TypeError );
});

test( 'dposvx (column-major) writes rcond into the provided array and matches strided', function t() {
	const a = system();
	const b = system();
	const equedA = [ 'none' ];
	const equedB = [ 'none' ];
	const r1 = dposvx( 'column-major', 'not-factored', 'upper', 3, 2, a.A, 3, a.AF, 3, equedA, a.s, 1, a.B, 3, a.X, 3, a.rcond, a.FERR, 1, a.BERR, 1, null, null ); // eslint-disable-line max-len
	const r2 = strided( 'not-factored', 'upper', 3, 2, b.A, 1, 3, 0, b.AF, 1, 3, 0, equedB, b.s, 1, 0, b.B, 1, 3, 0, b.X, 1, 3, 0, b.rcond, b.FERR, 1, 0, b.BERR, 1, 0, new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	assert.deepStrictEqual( r1, r2 );
	assert.strictEqual( r1, 0 );
	assert.deepStrictEqual( equedA, equedB );
	assert.strictEqual( equedA[ 0 ], 'none' );
	assert.ok( a.rcond[ 0 ] > 0.0 );
	assert.deepStrictEqual( a.rcond, b.rcond );
	assert.deepStrictEqual( a.X, b.X );
	assert.deepStrictEqual( a.AF, b.AF );
	assert.deepStrictEqual( a.FERR, b.FERR );
	assert.deepStrictEqual( a.BERR, b.BERR );
});

test( 'dposvx (row-major) matches column-major on the transposed layout', function t() {
	const a = system();
	const b = system();

	// A is symmetric, so its row-major storage is identical; transpose B (3x2):
	const Brm = new Float64Array( [ 6.0, 2.0, 8.0, -1.0, 4.0, 5.0 ] );
	const Xrm = new Float64Array( 6 );
	let i;
	dposvx( 'column-major', 'not-factored', 'upper', 3, 2, a.A, 3, a.AF, 3, [ 'none' ], a.s, 1, a.B, 3, a.X, 3, a.rcond, a.FERR, 1, a.BERR, 1, null, null ); // eslint-disable-line max-len
	dposvx( 'row-major', 'not-factored', 'lower', 3, 2, b.A, 3, b.AF, 3, [ 'none' ], b.s, 1, Brm, 2, Xrm, 2, b.rcond, b.FERR, 1, b.BERR, 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( a.rcond[ 0 ], b.rcond[ 0 ] );
	for ( i = 0; i < 3; i++ ) {
		assert.strictEqual( Xrm[ ( i * 2 ) ], a.X[ i ] );
		assert.strictEqual( Xrm[ ( i * 2 ) + 1 ], a.X[ 3 + i ] );
	}
});

test( 'dposvx returns the reference INFO (-10), not a throw, for a zero scale factor with fact = factored and equed = yes', function t() {
	const tc = bad_scale_zero;
	const A = new Float64Array( [ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ] );
	const AF = new Float64Array( 9 );
	const X = new Float64Array( [ -7.0, -7.0, -7.0 ] );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0 ] );
	const BERR = new Float64Array( [ -7.0 ] );
	const eq = [ 'none' ];
	dposvx( 'column-major', 'not-factored', 'upper', 3, 1, A, 3, AF, 3, eq, new Float64Array( 3 ), 1, new Float64Array( [ 5.5, 5.0, 3.5 ] ), 3, new Float64Array( 3 ), 3, new Float64Array( 1 ), new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, null, null ); // eslint-disable-line max-len
	eq[ 0 ] = 'yes';
	const info = dposvx( 'column-major', 'factored', 'upper', 3, 1, A, 3, AF, 3, eq, new Float64Array( [ 1.0, 0.0, 1.0 ] ), 1, new Float64Array( [ 1.0, 2.0, 3.0 ] ), 3, X, 3, rcond, FERR, 1, BERR, 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( eq[ 0 ], 'yes', 'equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});
