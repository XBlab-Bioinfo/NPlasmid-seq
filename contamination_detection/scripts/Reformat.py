import os

print("Rename files with the specified suffix into a standardized format / 将指定的文件类型的文件改名为统一格式！")
sub = input("Input file suffix / 输入文件后缀：")
files = list(os.listdir())
files.remove('Reformat.py')
i = 1
for file in files:
    if file.endswith(sub):
        file_name = file.strip(sub)
        file_rename = f'umi{i}_{file_name}_bins{sub}'
        os.rename(file, file_rename)
        i += 1

print('done')
    