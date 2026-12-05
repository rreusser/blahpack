/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarf from './../lib/dlarf.js';
import { assertNullWorkspaceSufficient, values } from '../../../../test/harness/nullwork.js';


// TESTS //

test( 'dlarf is a function', function t() {
	assert.strictEqual( typeof dlarf, 'function', 'is a function' );
});

test( 'dlarf has expected arity', function t() {
	assert.strictEqual( dlarf.length, 10, 'has expected arity' );
});

test( 'dlarf throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dlarf( 'invalid', 'left', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dlarf throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dlarf( 'row-major', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dlarf throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dlarf( 'row-major', 'left', -1, new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dlarf throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlarf( 'row-major', 'left', new Float64Array( 4 ), -1, 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

// CONVENTIONS D5c (ticket 0060): with WORK = null the wrapper must allocate a
// sufficient workspace, so results are identical to an ample caller buffer.
test( 'dlarf: WORK = null allocates a sufficient workspace (both sides)', function t() {
	const M = 5;
	const N = 4;
	[ 'left', 'right' ].forEach( function each( side ) {
		const nq = ( side === 'left' ) ? M : N;
		assertNullWorkspaceSufficient( dlarf, function args() {
			return [ 'column-major', side, M, N, values( nq, 1 ), 1, 0.7, values( M * N, 2 ), M, null ];
		}, 9, function ample() {
			return new Float64Array( 1000 );
		}, 'dlarf ' + side );
	});
});

test( 'dlarf: side right with a negative strideV takes v of length N', function t() {
	// M = 2, N = 3: v has N elements; stride2offset must use N, not M
	const C1 = new Float64Array( [ 1, 4, 2, 5, 3, 6 ] );
	const C2 = new Float64Array( C1 );
	dlarf( 'column-major', 'right', 2, 3, new Float64Array( [ 1.0, 0.5, 0.25 ] ), 1, 1.5, C1, 2, new Float64Array( 2 ) ); // eslint-disable-line max-len
	dlarf( 'column-major', 'right', 2, 3, new Float64Array( [ 0.25, 0.5, 1.0 ] ), -1, 1.5, C2, 2, new Float64Array( 2 ) ); // eslint-disable-line max-len
	assert.deepStrictEqual( Array.from( C2 ), Array.from( C1 ) );
});
