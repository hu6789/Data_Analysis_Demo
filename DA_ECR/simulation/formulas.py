"""计算冻结模型中的标量算术表达式，并返回实际使用的输入。"""

import ast
import operator
from math import isfinite


BINARY_OPERATIONS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}

UNARY_OPERATIONS = {
    ast.UAdd: operator.pos,
    ast.USub: operator.neg,
}


def _finite_number(value, label):
    if type(value) not in (int, float):
        raise ValueError(f"{label}: 需要实数，收到 {value!r}")
    try:
        number = float(value)
    except OverflowError as error:
        raise ValueError(f"{label}: 数值超出范围") from error
    if not isfinite(number):
        raise ValueError(f"{label}: 需要有限数值")
    return number


def evaluate_formula(expression, inputs):
    """计算一个表达式，返回原公式、实际代入的变量和结果。"""
    if not isinstance(expression, str) or not expression.strip():
        raise ValueError("公式需要是非空文本")

    try:
        tree = ast.parse(expression.strip(), mode="eval")
    except SyntaxError as error:
        raise ValueError(f"公式语法有误：{expression!r}") from error

    used = {}

    def calculate(node):
        if isinstance(node, ast.Constant):
            return _finite_number(node.value, "公式常数")

        if isinstance(node, ast.Name):
            name = node.id
            if name not in inputs:
                raise ValueError(f"公式缺少变量：{name}")
            used[name] = _finite_number(inputs[name], name)
            return used[name]

        if isinstance(node, ast.UnaryOp) and type(node.op) in UNARY_OPERATIONS:
            return UNARY_OPERATIONS[type(node.op)](calculate(node.operand))

        if isinstance(node, ast.BinOp) and type(node.op) in BINARY_OPERATIONS:
            left = calculate(node.left)
            right = calculate(node.right)
            operation = BINARY_OPERATIONS[type(node.op)]
            try:
                value = operation(left, right)
            except ArithmeticError as error:
                raise ValueError(f"公式 {expression!r} 运算失败：{error}") from error
            return _finite_number(value, f"公式 {expression!r} 的中间结果")

        raise ValueError(f"公式含未支持的写法：{ast.dump(node, include_attributes=False)}")

    value = calculate(tree.body)
    return {"expression": expression, "inputs": used, "value": value}
