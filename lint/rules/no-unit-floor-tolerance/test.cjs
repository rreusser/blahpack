'use strict';

// Fixture-driven tests for the no-unit-floor-tolerance rule (see lint/lib/fixture-test.cjs).
//
// Run:  node --test lint/rules/no-unit-floor-tolerance/test.cjs

require( '../../lib/fixture-test.cjs' )( 'no-unit-floor-tolerance', require( './rule.cjs' ), __dirname );
