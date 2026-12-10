'use strict';

// Fixture-driven tests for the spec-index-base rule (see lint/lib/fixture-test.cjs).
//
// Run:  node --test lint/rules/spec-index-base/test.cjs

require( '../../lib/fixture-test.cjs' )( 'spec-index-base', require( './rule.cjs' ), __dirname );
