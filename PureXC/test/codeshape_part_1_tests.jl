# The code-shape items on share 1 of 2 of the bench cells: the functionals `FUNCTIONALS[1:2:end]`.
@testitem "point loops vectorize at the host's width, share 1 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_vectorize(1, 2)
end

@testitem "dense and checked point loops agree bit for bit, share 1 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_equal(1, 2)
end

@testitem "point loop operation budget, share 1 of 2" setup = [CodeShape] begin
    using .CodeShape
    CodeShape.check_budget(1, 2)
end
