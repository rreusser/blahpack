/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlarf from './../lib/zlarf.js';
import { assertNullWorkspaceSufficient, values } from '../../../../test/harness/nullwork.js';


// TESTS //

test( 'zlarf is a function', function t() {
	assert.strictEqual( typeof zlarf, 'function', 'is a function' );
});

test( 'zlarf has expected arity', function t() {
	assert.strictEqual( zlarf.length, 10, 'has expected arity' );
});

test( 'zlarf throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlarf( 'invalid', 'left', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zlarf throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		zlarf( 'row-major', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zlarf throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zlarf( 'row-major', 'left', -1, new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zlarf throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlarf( 'row-major', 'left', new Float64Array( 4 ), -1, 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

// CONVENTIONS D5c (ticket 0060): with WORK = null the wrapper must allocate a
// sufficient workspace, so results are identical to an ample caller buffer.
test( 'zlarf: WORK = null allocates a sufficient workspace (both sides)', function t() {
	const M = 5;
	const N = 4;
	[ 'left', 'right' ].forEach( function each( side ) {
		const nq = ( side === 'left' ) ? M : N;
		assertNullWorkspaceSufficient( zlarf, function args() {
			return [ 'column-major', side, M, N, new Complex128Array( values( 2 * nq, 1 ) ), 1, new Complex128Array( [ 0.7, -0.2 ] ), new Complex128Array( values( 2 * M * N, 2 ) ), M, null ];
		}, 9, function ample() {
			return new Complex128Array( 1000 );
		}, 'zlarf ' + side );
	});
});
