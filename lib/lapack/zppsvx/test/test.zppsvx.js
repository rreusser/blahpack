/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zppsvx from './../lib/zppsvx.js';


// TESTS //

test( 'zppsvx is a function', function t() {
	assert.strictEqual( typeof zppsvx, 'function', 'is a function' );
});

test( 'zppsvx has expected arity', function t() {
	assert.strictEqual( zppsvx.length, 21, 'has expected arity' );
});

test( 'zppsvx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zppsvx( 'column-major', 2, 'invalid', new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zppsvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zppsvx( 'column-major', 'equilibrate', 'upper', -1, 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zppsvx throws RangeError for negative nrhs', function t() {
	assert.throws( function throws() {
		zppsvx( 'column-major', 'equilibrate', 'upper', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zppsvx returns INFO = -8 (does not throw) for a scale factor that is not positive when fact is factored', function t() {
	// Upper packed A = [ 4 1; 1 3 ]: factor it first, then pass S with a zero entry.
	const AP = new Complex128Array( [ 4.0, 0.0, 1.0, 0.0, 3.0, 0.0 ] );
	const AFP = new Complex128Array( 3 );
	const X = new Complex128Array( [ -7.0, -7.0, -7.0, -7.0 ] );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0 ] );
	const BERR = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	let info;
	info = zppsvx( 'column-major', 'not-factored', 'upper', 2, 1, AP, AFP, equed, new Float64Array( 2 ), 1, new Complex128Array( [ 6.0, 0.0, 7.0, 0.0 ] ), 2, new Complex128Array( 2 ), 2, new Float64Array( 1 ), new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'factor' );
	equed[ 0 ] = 'yes';
	info = zppsvx( 'column-major', 'factored', 'upper', 2, 1, AP, AFP, equed, new Float64Array( [ 0.0, 1.0 ] ), 1, new Complex128Array( [ 6.0, 0.0, 7.0, 0.0 ] ), 2, X, 2, rcond, FERR, 1, BERR, 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( info, -8, 'info' );
	assert.strictEqual( equed[ 0 ], 'yes', 'equed' );
	assert.deepStrictEqual( Array.from( reinterpret( X, 0 ) ), [ -7.0, -7.0, -7.0, -7.0 ], 'X' );
	assert.strictEqual( rcond[ 0 ], -7.0, 'rcond' );
	assert.strictEqual( FERR[ 0 ], -7.0, 'FERR' );
	assert.strictEqual( BERR[ 0 ], -7.0, 'BERR' );
});
