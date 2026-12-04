/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import base from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import zero from './fixtures/zero.json' with { type: 'json' };
import negative from './fixtures/negative.json' with { type: 'json' };

// TESTS //

test( 'dcabs1: computes |Re(z)| + |Im(z)| for (3+4i)', function t() {
	const tc = basic;
	assert.equal( base( new Complex128( 3, 4 ) ), tc.result );
});

test( 'dcabs1: returns 0 for (0+0i)', function t() {
	const tc = zero;
	assert.equal( base( new Complex128( 0, 0 ) ), tc.result );
});

test( 'dcabs1: handles negative components', function t() {
	const tc = negative;
	assert.equal( base( new Complex128( -5, 12 ) ), tc.result );
});
