import numpy as np


class MyClass:

    def __init__(self, func):
        self.func = func

    def call_func(self):
        param = 22
        return self.func[0]()


# make sure the lambda function has access to the closed parameter
param = np.ones(10)
lambda_func = [lambda: param[2] + 5, lambda: param[4] + 5]

my_instance = MyClass(lambda_func)
result = my_instance.call_func()
print(result)  # should output 15
