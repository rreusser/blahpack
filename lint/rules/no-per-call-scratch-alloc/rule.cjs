'use strict';

// Disallow allocating a small Float64Array or Int32Array on every call of a
// base.js function (CONVENTIONS X12, ticket 0171).
//
// `new Float64Array( 1 )` as an out-parameter (`cs`, `sn`, `scale`) or
// `new Int32Array( 4 )` as a seed is a heap allocation on every call, often of
// a routine called in a loop. Use a module-level array instead, zeroed where
// it used to be allocated unless every element is written before it is read:
//
//     const CS = new Float64Array( 1 );   // module level
//     dlartg( f, g, CS, SN, R );
//
// This is safe because no call re-enters a module while its arrays are live
// (`node bin/check-complex-scalars.mjs`). `bin/codemod-real-scratch.mjs` does
// the rewrite.
//
// Allowed: a module that takes a callback (`@param {Function}`: user code
// could re-enter it), an array stored on an object (`state.x = ...`, which
// outlives the call) or returned, and anything at module level.

var path = require( 'path' );


// VARIABLES //

var TYPED = /^(Float64|Int32)Array$/;


// FUNCTIONS //

function inFunction( ancestors ) {
	return ancestors.some( function some( a ) {
		return /Function/.test( a.type );
	});
}

function isSmall( arg ) {
	if ( !arg ) {
		return false;
	}
	if ( arg.type === 'ArrayExpression' ) {
		return arg.elements.length <= 8;
	}
	return arg.type === 'Literal' && typeof arg.value === 'number' && arg.value >= 1 && arg.value <= 8;
}


// RULE //

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow a per-call small Float64Array or Int32Array in base.js'
		},
		'messages': {
			'scratch': 'per-call small `new {{type}}`: use module-level scratch, zeroed here unless every element is written before it is read (X12, ticket 0171)'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var src = context.sourceCode || context.getSourceCode();
		var fn = context.filename || ( context.getFilename && context.getFilename() ) || '';
		if ( path.basename( fn ) !== 'base.js' || /@param \{Function\}/.test( src.getText() ) ) {
			return {};
		}
		return {
			'NewExpression': function check( node ) {
				var ancestors = src.getAncestors ? src.getAncestors( node ) : context.getAncestors();
				var parent = node.parent;
				if ( node.callee.type !== 'Identifier' || !TYPED.test( node.callee.name ) || !isSmall( node.arguments[ 0 ] ) || !inFunction( ancestors ) ) {
					return;
				}
				if ( parent.type === 'ReturnStatement' ) {
					return;
				}
				if ( parent.type === 'AssignmentExpression' && parent.right === node && parent.left.type === 'MemberExpression' ) {
					return;
				}
				context.report({ 'node': node, 'messageId': 'scratch', 'data': { 'type': node.callee.name } });
			}
		};
	}
};


// EXPORTS //

module.exports = rule;
