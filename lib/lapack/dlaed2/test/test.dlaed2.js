/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaed2 from './../lib/dlaed2.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlaed2 is a function', function t() {
	assert.strictEqual( typeof dlaed2, 'function', 'is a function' );
});

test( 'dlaed2 has expected arity', function t() {
	assert.strictEqual( dlaed2.length, 27, 'has expected arity' );
});

test( 'dlaed2 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const k = new Int32Array( 1 );
		const rho = new Float64Array( 1 );
		rho[ 0 ] = 2;
		dlaed2( 'column-major', k, -1, 2, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, rho, 2, 1, new Float64Array( 4 ), 1, 2, 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dlaed2: a negative COLTYP stride with N < 4 writes the four column-type counts (COLTYP has max(N,4) elements)', function t() {
	const N = 3;
	const n1 = 1;
	const nc = 4;
	const Q0 = [ 1.0, 0.0, 0.0, 0.0, 0.8, 0.6, 0.0, -0.6, 0.8 ];
	const d0 = [ 1.5, 0.5, 2.5 ];
	const z0 = [ 0.7, 0.6, -0.4 ];
	const indxq0 = [ 0, 0, 1 ];
	const e = {
		'k': new Int32Array( 1 ),
		'd': new Float64Array( d0 ),
		'Q': new Float64Array( Q0 ),
		'INDXQ': new Int32Array( indxq0 ),
		'rho': new Float64Array( [ 0.75 ] ),
		'z': new Float64Array( z0 ),
		'DLAMBDA': new Float64Array( N ),
		'w': new Float64Array( N ),
		'Q2': new Float64Array( N * N ),
		'INDX': new Int32Array( N ),
		'INDXC': new Int32Array( N ),
		'INDXP': new Int32Array( N ),
		'COLTYP': new Int32Array( nc )
	};
	const a = {
		'k': new Int32Array( 1 ),
		'd': new Float64Array( d0 ),
		'Q': new Float64Array( Q0 ),
		'INDXQ': new Int32Array( indxq0 ),
		'rho': new Float64Array( [ 0.75 ] ),
		'z': new Float64Array( z0 ),
		'DLAMBDA': new Float64Array( N ),
		'w': new Float64Array( N ),
		'Q2': new Float64Array( N * N ),
		'INDX': new Int32Array( N ),
		'INDXC': new Int32Array( N ),
		'INDXP': new Int32Array( N ),
		'COLTYP': new Int32Array( nc )
	};
	let einfo;
	let info;
	let key;
	let i;

	einfo = base( e.k, N, n1, e.d, 1, 0, e.Q, 1, N, 0, e.INDXQ, 1, 0, e.rho, e.z, 1, 0, e.DLAMBDA, 1, 0, e.w, 1, 0, e.Q2, 1, 0, e.INDX, 1, 0, e.INDXC, 1, 0, e.INDXP, 1, 0, e.COLTYP, 1, 0 ); // eslint-disable-line max-len
	info = dlaed2( 'column-major', a.k, N, n1, a.d, 1, a.Q, N, a.INDXQ, 1, a.rho, a.z, 1, a.DLAMBDA, 1, a.w, 1, a.Q2, 1, a.INDX, 1, a.INDXC, 1, a.INDXP, 1, a.COLTYP, -1 ); // eslint-disable-line max-len
	assert.strictEqual( info, einfo );
	for ( key in e ) {
		if ( key !== 'COLTYP' ) {
			assert.deepStrictEqual( a[ key ], e[ key ], key );
		}
	}
	for ( i = 0; i < nc; i++ ) {
		assert.ok( Object.is( a.COLTYP[ nc - 1 - i ], e.COLTYP[ i ] ), 'COLTYP[' + i + ']' );
	}
});
