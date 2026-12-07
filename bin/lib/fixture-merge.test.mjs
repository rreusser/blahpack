/**
* Tests of the fixture merge bin/sync-fixtures.mjs applies.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import { merge } from './fixture-merge.mjs';

test( 'numbers come from the Fortran; strings and mapped values stay', () => {
	assert.deepEqual( merge( { 'x': 1, 'equed': 'none' }, { 'x': 2, 'equed': 'N' } ), { 'x': 2, 'equed': 'none' } );
});

test( 'a hex bits value (Z16.16) is refreshed like a number', () => {
	const have = { 'bits': [ '3FF0000000000000', '8000000000000000' ] };
	const fortran = { 'bits': [ '3FF0000000000000', '0000000000000000' ] };
	assert.deepEqual( merge( have, fortran ), fortran );
});

test( 'a hex bits array whose length changed is taken whole', () => {
	assert.deepEqual( merge( { 'bits': [ '3FF0000000000000' ] }, { 'bits': [ '4000000000000000', '8000000000000000' ] } ), { 'bits': [ '4000000000000000', '8000000000000000' ] } );
});

test( 'a string that is not sixteen hex digits is kept', () => {
	assert.deepEqual( merge( { 'job': 'compute' }, { 'job': 'ABCDEF0123456789A' } ), { 'job': 'compute' } );
	assert.deepEqual( merge( { 'v': '3FF0000000000000' }, { 'v': 1 } ), { 'v': '3FF0000000000000' } );
});
