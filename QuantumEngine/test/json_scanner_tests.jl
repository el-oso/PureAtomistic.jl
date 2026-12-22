@testitem "json scanner: values" begin
    using QuantumEngine.IO: parse_json_value, JSONValue, JSONKind
    using QuantumEngine.IO: JSONNull, JSONBool, JSONInt, JSONString, JSONArray, JSONObject
    v = parse_json_value("{\"a\":1,\"a\":[true,null,\"s\"],\"b\":{}}")
    @test v.kind == JSONObject
    @test v.keys == ["a", "a", "b"]
    @test [x.kind for x in v.items[2].items] == [JSONBool, JSONNull, JSONString]
    @test v.items[2].items[1].int == 1
    @test v.items[3].keys == String[]
    @test parse_json_value(" \t\r\n[] ").kind == JSONArray
    @test parse_json_value(SubString("x[1]", 2)).items[1].int == 1
end

@testitem "json scanner: numbers" begin
    using QuantumEngine.IO: parse_json_value, JSONInt, JSONBigInt, JSONFloat
    using QuantumEngine.Errors: JSONSyntaxError
    v = parse_json_value("9223372036854775807")
    @test v.kind == JSONInt && v.int == typemax(Int)
    v = parse_json_value("-9223372036854775808")
    @test v.kind == JSONInt && v.int == typemin(Int)
    for s in ("9223372036854775808", "-9223372036854775809")
        w = parse_json_value(s)
        @test w.kind == JSONBigInt && w.str == s && w.num == parse(Float64, s)
    end
    v = parse_json_value("-0")
    @test v.kind == JSONInt && v.int == 0
    v = parse_json_value("1E2")
    @test v.kind == JSONFloat && v.num == 100.0
    @test parse_json_value("2.5e-1").num == 0.25
    @test parse_json_value("1e400").num == Inf
    @test parse_json_value("-1e400").num == -Inf
    @test parse_json_value("1e-400").num === 0.0
    @test parse_json_value("3").num === 3.0
    for (text, pos, what) in (
            ("01", 2, "trailing text after the value"), ("1.", 1, "invalid number"), ("1e", 1, "invalid number"),
            ("-", 1, "invalid number"), ("+1", 1, "unexpected character"), (".5", 1, "unexpected character"),
            ("[NaN]", 2, "unexpected character"), ("Infinity", 1, "unexpected character"),
        )
        @test_throws "json: invalid JSON at byte position $pos: $what" parse_json_value(text)
    end
end

@testitem "json scanner: strings" begin
    using QuantumEngine.IO: parse_json_value
    @test parse_json_value("\"\\\"\\\\\\/\\b\\f\\n\\r\\t\"").str == "\"\\/\b\f\n\r\t"
    @test parse_json_value("\"\\u00e9\"").str == "é"
    @test parse_json_value("\"\\ud83d\\ude00\"").str == "😀"
    @test parse_json_value("\"é😀\"").str == "é😀"
    @test parse_json_value("\"€\"").str == "€"
    for (text, pos, what) in (
            ("\"\\ud83d\"", 2, "unpaired surrogate"), ("\"\\ude00\"", 2, "unpaired surrogate"),
            ("\"\\x\"", 3, "invalid escape"), ("\"\\u00zz\"", 6, "invalid escape"), ("\"\\u00", 6, "unexpected end of input"),
            ("\"\\", 3, "unexpected end of input"), ("\"\\ud83d\\u0041\"", 2, "unpaired surrogate"),
            ("\"\xe2\x82\"", 2, "invalid UTF-8 in string"), ("\"\xc3\"", 2, "invalid UTF-8 in string"), ("\"\xf0\x9f\x98\"", 2, "invalid UTF-8 in string"), ("\"a\nb\"", 3, "control character in string"),
            ("\"abc", 5, "unexpected end of input"), ("\"\xff\"", 2, "invalid UTF-8 in string"),
        )
        @test_throws "json: invalid JSON at byte position $pos: $what" parse_json_value(text)
    end
end

@testitem "json scanner: errors" begin
    using QuantumEngine.IO: parse_json_value, JSONArray
    using QuantumEngine.Errors: JSONSyntaxError
    @test_throws "json: invalid JSON at byte position 14: expected a string key" parse_json_value("{\"charge\": 1,}")
    @test_throws "json: invalid JSON at byte position 5: unexpected end of input" parse_json_value("[1, ")
    @test_throws "json: invalid JSON at byte position 1: unexpected end of input" parse_json_value("")
    for (text, pos, what) in (
            ("{", 2, "unexpected end of input"), ("{\"a\"", 5, "unexpected end of input"), ("{\"a\":1", 7, "unexpected end of input"),
            ("[1", 3, "unexpected end of input"), ("tru", 4, "unexpected end of input"), ("trux", 4, "unexpected character"),
            ("nulx", 4, "unexpected character"), ("fals", 5, "unexpected end of input"),
            ("{\"a\":"^1001, 5001, "nesting deeper than 1000"),
        )
        @test_throws "json: invalid JSON at byte position $pos: $what" parse_json_value(text)
    end
    @test_throws "json: invalid JSON at byte position 3: trailing text after the value" parse_json_value("1 2")
    @test_throws "json: invalid JSON at byte position 6: expected ':'" parse_json_value("{\"a\" 1}")
    @test_throws "json: invalid JSON at byte position 4: expected ',' or ']'" parse_json_value("[1 2]")
    @test_throws "json: invalid JSON at byte position 8: expected ',' or '}'" parse_json_value("{\"a\":1 2}")
    @test parse_json_value("["^1000 * "]"^1000).kind == JSONArray
    @test_throws "json: invalid JSON at byte position 1001: nesting deeper than 1000" parse_json_value("["^1001)
    @test_throws JSONSyntaxError parse_json_value("["^100_000)
end

@testitem "json writer" begin
    using QuantumEngine.IO: JSONFloat, JSONString, JSONValue, parse_json_value, write_json
    text = "{\"a\": [null, true, false, -3, 0.1, 1.0e-300, 123456789012345678901], \"é \\\"\\\\\": \"line\\u000a\\u001f\", \"empty\": [], \"o\": {}}"
    v = parse_json_value(text)
    @test sprint(write_json, v) == text
    scalar(kind, num, str) = JSONValue(kind, 0, num, str, String[], JSONValue[])
    @test [sprint(write_json, scalar(JSONFloat, x, "")) for x in (Inf, -Inf, NaN)] == ["null", "null", "null"]
    # A byte that is no UTF-8, and a surrogate.
    @test sprint(write_json, scalar(JSONString, 0.0, "a\xffb")) == "\"a�b\""
    @test parse_json_value(sprint(write_json, scalar(JSONString, 0.0, "\xed\xa0\x80"))).str |> isvalid
end
