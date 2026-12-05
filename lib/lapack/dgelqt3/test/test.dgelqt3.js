/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgelqt3 from './../lib/dgelqt3.js';


// TESTS //

test( 'dgelqt3 is a function', function t() {
	assert.strictEqual( typeof dgelqt3, 'function', 'is a function' );
});

test( 'dgelqt3 has expected arity', function t() {
	assert.strictEqual( dgelqt3.length, 7, 'has expected arity' );
});

test( 'dgelqt3 throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dgelqt3( 'invalid', 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dgelqt3 throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dgelqt3( 'row-major', -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dgelqt3 throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgelqt3( 'row-major', 2, -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2 );
	}, RangeError );
});
