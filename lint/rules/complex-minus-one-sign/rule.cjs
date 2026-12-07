'use strict';

// Require a complex minus one written as (-1, +0) to say which reference form
// it translates (ticket 0148).
//
// The reference's `-CONE` (and `-ONE` of a complex ONE = (1, 0)) negates both
// parts, giving (-1, -0). `new Complex128( -1.0, 0.0 )` is (-1, +0), and exact
// zeros computed from it then carry the other sign (ticket 0147 fixed 70
// modules). (-1, +0) is right only where the reference itself writes it:
// `DCMPLX( -ONE, ZERO )`, a PARAMETER `(-1.0D+0, 0.0D+0)`, or a real -1
// converted to complex. Such a site carries a comment on the same line, or the
// line above, naming the reference form and containing the word `reference`;
// every other one should be `new Complex128( -1.0, -0.0 )`.

function isNumber( node, value ) {
	return node.type === 'Literal' && node.value === value;
}

function isMinusOne( node ) {
	return node.type === 'UnaryExpression' && node.operator === '-' && isNumber( node.argument, 1 );
}

function isPositiveZero( node ) {
	if ( node.type === 'UnaryExpression' && node.operator === '+' ) {
		node = node.argument;
	}
	return isNumber( node, 0 );
}

var rule = {
	'meta': {
		'docs': {
			'description': 'require `new Complex128( -1, +0 )` to cite the reference form it translates'
		},
		'messages': {
			'positiveZero': '`new Complex128( -1.0, 0.0 )` is (-1, +0), but the reference\'s `-CONE` is (-1, -0) (ticket 0147). Write `new Complex128( -1.0, -0.0 )`, or, where the reference itself writes (-1, +0) (`DCMPLX( -ONE, ZERO )`, a `(-1.0D+0, 0.0D+0)` PARAMETER, a real -1), say so in a comment on this line or the line above that contains the word `reference`.'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var sourceCode = context.sourceCode || context.getSourceCode();

		function cited( node ) {
			var line = node.loc.start.line;
			return sourceCode.getAllComments().some( function some( c ) {
				return ( c.loc.end.line === line || c.loc.end.line === line - 1 || c.loc.start.line === node.loc.end.line ) && /reference/i.test( c.value );
			});
		}

		return {
			'NewExpression': function onNew( node ) {
				var args = node.arguments;
				if ( node.callee.type !== 'Identifier' || node.callee.name !== 'Complex128' || args.length !== 2 ) {
					return;
				}
				if ( !isMinusOne( args[ 0 ] ) || !isPositiveZero( args[ 1 ] ) ) {
					return;
				}
				if ( cited( node ) ) {
					return;
				}
				context.report({
					'node': node,
					'messageId': 'positiveZero'
				});
			}
		};
	}
};

module.exports = rule;
