import os  # 用于文件和路径操作
import shutil  # 用于复制文件
import subprocess  # 用于运行外部程序

# 配置路径
cpp_executable = "./EasyBC"  # 替换为你的 C++ 可执行文件路径
working_directory = "./cmake-build-debug"  # 程序的工作目录
parameter_folder = "./parameters"  # 存放参数文件的文件夹路径
output_folder = "./results"        # 存放结果的文件夹路径
runtime_parameter_file = "./parameters.txt"  # 实际运行时读取的参数文件

# 确保结果文件夹存在（如果不存在就创建）
os.makedirs(output_folder, exist_ok=True)

# 遍历参数文件夹中的所有参数文件
for parameter_file in sorted(os.listdir(parameter_folder)):
    # 只处理以 .txt 结尾的文件（忽略其他文件）
    if parameter_file.endswith(".txt"):
        parameter_path = os.path.join(parameter_folder, parameter_file)  # 构造参数文件的完整路径
        # 打印正在执行的参数文件的名称
        print(f"Running with parameters from: {parameter_path}")

        # 将参数文件复制到 parameters.txt（运行时参数文件）
        shutil.copyfile(parameter_path, runtime_parameter_file)

        # # 打印当前复制的参数文件内容
        # print(f"Running with parameters from: {parameter_path}")
        # with open(runtime_parameter_file, "r") as f:
        #     print(f"parameters.txt content:\n{f.read()}")


        # 执行 C++ 程序
        try:
            # 使用 subprocess.run 来调用 C++ 程序
            # 参数文件路径作为参数传递给程序
            result = subprocess.run(
                [cpp_executable],  # 程序,
                cwd=working_directory,  # 设置工作目录
                capture_output=True,  # 捕获程序输出
                text=True,  # 将输出解码为字符串
                check=True  # 如果程序返回非零值，抛出异常
            )

            # 构造输出文件路径（使用参数文件的名称，例如 parameter_example.txt -> example_output.txt）
            output_file = os.path.join(output_folder, f"{parameter_file.replace('parameter_', '').replace('.txt', '')}_output.txt")

            # 将程序输出保存到文件
            with open(output_file, "w") as f:
                f.write(result.stdout)

            # 打印成功消息
            print(f"Finished: Output saved to {output_file}")

        except subprocess.CalledProcessError as e:
            # 如果程序运行失败，打印错误信息
            print(f"Error running {cpp_executable} with {parameter_file}")
            print(f"Error message: {e.stderr}")