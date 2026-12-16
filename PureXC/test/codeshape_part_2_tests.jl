# The code-shape items on share 2 of 2 of the bench cells: the functionals `FUNCTIONALS[2:2:end]`.
@testitem "point loops vectorize at the host's width, share 2 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_vectorize(2, 2)
end

@testitem "dense and checked point loops agree bit for bit, share 2 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_equal(2, 2)
end

@testitem "point loop operation budget, share 2 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_budget(2, 2)
end
