'use strict';

// Disallow a tolerance denominator of max(|expected|, 1) in tests.
//
//     relErr = Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1.0 );
//
// is a relative error only when |expected| >= 1. Below 1 it is an absolute
// error, so with a tolerance of 1e-12 any output smaller than about 1e-12
// (a backward error, an error bound, an rcond near 0, a small entry of a
// vector) passes whatever its value. Divide by |expected| instead, with 1
// only when expected is exactly 0:
//
//     relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
//
// Ticket 0145. See README.md.

var path = require( 'path' );

function isTestFile( filename ) {
	return filename.split( path.sep ).join( '/' ).indexOf( '/test/' ) !== -1;
}

function isOne( node ) {
	return node && node.type === 'Literal' && node.value === 1;
}

function isMathCall( node, name ) {
	return node && node.type === 'CallExpression' && node.callee.type === 'MemberExpression' && !node.callee.computed && node.callee.object.type === 'Identifier' && node.callee.object.name === 'Math' && node.callee.property.name === name;
}

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow max(|expected|, 1) tolerance denominators, which turn a relative check into an absolute one below 1'
		},
		'messages': {
			'unitFloor': '`{{text}}` makes the comparison absolute whenever |value| < 1, so small outputs (backward errors, error bounds, tiny entries) go unchecked. Divide by `( ( {{arg}} === 0.0 ) ? 1.0 : Math.abs( {{arg}} ) )` (ticket 0145).'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var filename = context.filename || context.getFilename();
		var source = context.sourceCode || context.getSourceCode();
		if ( !isTestFile( filename ) ) {
			return {};
		}
		return {
			'CallExpression': function onCall( node ) {
				var abs;
				if ( !isMathCall( node, 'max' ) || node.arguments.length !== 2 ) {
					return;
				}
				if ( isOne( node.arguments[ 1 ] ) && isMathCall( node.arguments[ 0 ], 'abs' ) ) {
					abs = node.arguments[ 0 ];
				} else if ( isOne( node.arguments[ 0 ] ) && isMathCall( node.arguments[ 1 ], 'abs' ) ) {
					abs = node.arguments[ 1 ];
				} else {
					return;
				}
				context.report({
					'node': node,
					'messageId': 'unitFloor',
					'data': { 'text': source.getText( node ), 'arg': source.getText( abs.arguments[ 0 ] ) }
				});
			}
		};
	}
};

module.exports = rule;
