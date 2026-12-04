/* eslint-disable no-restricted-syntax */

// Layout invariance (CONVENTIONS S13): the same problem, stored row-major, with
// padded leading dimensions, offsets and non-unit or negative vector strides,
// gives the canonical result. These inputs reach the calls that the
// stride-provenance lint rule found passing a literal or another array's stride
// (test/harness/LEARNINGS.md, 2026-11-20).

// MODULES //

import test from 'node:test';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { real } from '../../../util.js';
import { specLayoutInvariant } from '../../../../test/harness/spec-layout.js';
import zgees from './../lib/strided.js';

// FUNCTIONS //

function generator( seed ) {
	let s = seed;
	return function next() {
		s = ( ( s * 1103515245 ) + 12345 ) % 2147483648;
		return ( s / 2147483648 ) - 0.5;
	};
}

function reals( rnd, n, scale ) {
	return Float64Array.from( { 'length': n }, function v() {
		return rnd() * scale;
	});
}

function complexes( rnd, n, scale ) {
	return new Complex128Array( reals( rnd, 2 * n, scale ) );
}


// TESTS //

// Scaled DOWN (norm > bignum) and scaled UP (norm < smlnum; it returned NaN
// before ticket 0026's zlahqr fix). `select` tests magnitude, not sign: W is
// recomputed from the Schur diagonal afterwards, so the sort decisions are the
// only place a mis-scaled W shows.
test( 'zgees: Schur form, eigenvalues and vectors do not depend on the storage layout (scaled, sorted)', function t() {
	const rnd = generator( 12345 );
	const N = 5;
	specLayoutInvariant( 'zgees', zgees, [ 'compute-vectors', 'sort', function select( w ) {
		return Math.abs( real( w ) ) > 3.0e149;
	}, N, complexes( rnd, N * N, 1.0e150 ), 1, N, 0, new Int32Array( 1 ), new Complex128Array( N ), 1, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( 10 * N ), 1, 0, new Float64Array( N ), 1, 0, new Uint8Array( N ), 1, 0 ] );
});

test( 'zgees: Schur form, eigenvalues and vectors do not depend on the storage layout (scaled up, sorted; ticket 0026)', function t() { // eslint-disable-line max-len
	const rnd = generator( 12345 );
	const N = 5;
	specLayoutInvariant( 'zgees', zgees, [ 'compute-vectors', 'sort', function select( w ) {
		return Math.abs( real( w ) ) > 3.0e-151;
	}, N, complexes( rnd, N * N, 1.0e-150 ), 1, N, 0, new Int32Array( 1 ), new Complex128Array( N ), 1, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( 10 * N ), 1, 0, new Float64Array( N ), 1, 0, new Uint8Array( N ), 1, 0 ] ); // eslint-disable-line max-len
});
