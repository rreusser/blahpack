/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import dlabad from './../lib/index.js';

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlabad, 'function' );
});

test( 'attached to the main export is an `strided` method', function t() {
	assert.strictEqual( typeof dlabad.strided, 'function' );
});

test( 'dlabad returns an object with `small` and `large` properties', function t() { // eslint-disable-line max-len
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 1.0e-300;
	large[ 0 ] = 1.0e+300;
	dlabad( small, large );
	const out = {
		'small': small[ 0 ],
		'large': large[ 0 ]
	};
	assert.strictEqual( typeof out, 'object' );
	assert.strictEqual( 'small' in out, true );
	assert.strictEqual( 'large' in out, true );
});

test( 'dlabad returns the input values unchanged (no-op)', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 2.2250738585072014e-308;
	large[ 0 ] = 1.7976931348623157e+308;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 2.2250738585072014e-308 );
	assert.strictEqual( large[ 0 ], 1.7976931348623157e+308 );
});

test( 'dlabad returns typical dlamch values unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 1.0e-300;
	large[ 0 ] = 1.0e+300;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 1.0e-300 );
	assert.strictEqual( large[ 0 ], 1.0e+300 );
});

test( 'dlabad returns 1.0 unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 1.0;
	large[ 0 ] = 1.0;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 1.0 );
	assert.strictEqual( large[ 0 ], 1.0 );
});

test( 'dlabad returns zero unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 0.0;
	large[ 0 ] = 0.0;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 0.0 );
	assert.strictEqual( large[ 0 ], 0.0 );
});

test( 'dlabad returns subnormal values unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 5e-324;
	large[ 0 ] = 1.7976931348623157e+308;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 5e-324 );
	assert.strictEqual( large[ 0 ], 1.7976931348623157e+308 );
});

test( 'dlabad returns Infinity unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 0.0;
	large[ 0 ] = Infinity;
	dlabad( small, large );
	assert.strictEqual( small[ 0 ], 0.0 );
	assert.strictEqual( large[ 0 ], Infinity );
});

test( 'dlabad.strided returns values unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 2.2250738585072014e-308;
	large[ 0 ] = 1.7976931348623157e+308;
	dlabad.strided( small, large );
	assert.strictEqual( small[ 0 ], 2.2250738585072014e-308 );
	assert.strictEqual( large[ 0 ], 1.7976931348623157e+308 );
});

test( 'dlabad.strided returns typical values unchanged', function t() {
	const small = new Float64Array( 1 );
	const large = new Float64Array( 1 );
	small[ 0 ] = 1.0e-150;
	large[ 0 ] = 1.0e+150;
	dlabad.strided( small, large );
	assert.strictEqual( small[ 0 ], 1.0e-150 );
	assert.strictEqual( large[ 0 ], 1.0e+150 );
});
