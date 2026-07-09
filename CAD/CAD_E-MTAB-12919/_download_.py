import os
import urllib.request
import time
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed

# 用于多线程下进度输出互斥
_print_lock = threading.Lock()

# 记录每个文件上一次打印的百分比，避免重复打印
_last_percent = {}
_last_percent_lock = threading.Lock()


def get_remote_file_size(url):
    try:
        req = urllib.request.Request(url, method='HEAD')
        with urllib.request.urlopen(req, timeout=10) as response:
            return int(response.headers.get('Content-Length', 0))
    except Exception as e:
        print(f'Failed to get remote file size for {url}: {str(e)}')
        return 0


def download_progress(block_num, block_size, total_size, start_byte, key):
    if total_size <= 0:
        return
    # 注意：block_num 从 1 开始计数（调用前已自增），所以这里用 (block_num-1)
    downloaded = start_byte + block_num * block_size
    percent = min(downloaded * 100 // total_size, 100)

    with _last_percent_lock:
        last = _last_percent.get(key, -1)
        # 仅在跨越 1% 边界 或 完成时打印
        if percent > last or downloaded >= total_size or percent >= 100:
            _last_percent[key] = percent
        else:
            return

    with _print_lock:
        print(f'  [{key}] Progress: {percent}% '
              f'({downloaded / (1024 * 1024):.1f} MB / '
              f'{total_size / (1024 * 1024):.1f} MB)')


def download_single_file(fastq_uri, output_path, max_retries=3):
    key = os.path.basename(output_path)

    local_size = 0
    if os.path.exists(output_path):
        local_size = os.path.getsize(output_path)

    remote_size = get_remote_file_size(fastq_uri)
    if remote_size == 0:
        print(f'Cannot get remote file size for {fastq_uri}, skipping')
        return False

    if local_size == remote_size:
        print(f'Skipping {key} - already complete')
        return True
    elif local_size > remote_size:
        print(f'Removing corrupted {key}')
        os.remove(output_path)
        local_size = 0
    elif local_size > 0:
        print(f'Resuming {key} from {local_size / (1024 * 1024):.1f} MB')

    for attempt in range(max_retries):
        try:
            # 每次重试前，重新读取本地真实大小，避免与已写入内容不一致
            local_size = os.path.getsize(output_path) if os.path.exists(output_path) else 0

            print(f'Downloading {fastq_uri} (attempt {attempt + 1})')
            req = urllib.request.Request(fastq_uri)
            if local_size > 0:
                # 用 add_header，而不是直接改 req.headers
                req.add_header('Range', f'bytes={local_size}-')

            with urllib.request.urlopen(req, timeout=300) as response, \
                    open(output_path, 'ab') as out_file:
                block_size = 65536
                block_num = 0

                # 检查服务器是否真正返回 206 Partial Content
                status = getattr(response, 'status', None) or response.getcode()
                if local_size > 0 and status != 206:
                    # 服务器不支持 Range，需要从头开始
                    print(f'  Server did not honor Range request (status={status}), restarting from 0')
                    out_file.seek(0)
                    out_file.truncate()
                    local_size = 0

                while True:
                    data = response.read(block_size)
                    if not data:
                        break
                    out_file.write(data)
                    block_num += 1
                    download_progress(block_num, block_size, remote_size, local_size, key)

            # 确保写入落盘
            out_file.flush() if not out_file.closed else None

            final_size = os.path.getsize(output_path)
            if final_size == remote_size:
                with _print_lock:
                    print(f'\nSuccessfully downloaded {key}')
                return True
            elif final_size > remote_size:
                # 服务端忽略 Range 又追加了完整内容，文件超长，删掉重来
                print(f'\nFile size {final_size} > remote {remote_size}, corrupted, restarting')
                os.remove(output_path)
                local_size = 0
                if attempt < max_retries - 1:
                    time.sleep(2)
                    continue
                return False
            else:
                print(f'\nDownload incomplete: {final_size} / {remote_size} bytes')
                if attempt < max_retries - 1:
                    local_size = final_size
                    time.sleep(2)
                    continue
                return False

        except Exception as e:
            print(f'\nAttempt {attempt + 1} failed for {key}: {str(e)}')
            # Bug fix: 异常退出时也要把本地真实大小同步回 local_size，
            # 否则下次重试 Range 起点错误，append 模式会写坏文件
            try:
                if os.path.exists(output_path):
                    local_size = os.path.getsize(output_path)
                else:
                    local_size = 0
            except Exception:
                local_size = 0
            if attempt < max_retries - 1:
                time.sleep(2)

    print(f'Failed to download {fastq_uri} after {max_retries} attempts')
    return False


def download_fastq_files(sdrf_file, max_workers=8):
    with open(sdrf_file, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    header = lines[0].strip().split('\t')
    ena_sample_idx = header.index('Comment[ENA_SAMPLE]')
    filename_idx = header.index('Comment[SUBMITTED_FILE_NAME]')
    fastq_uri_idx = header.index('Comment[FASTQ_URI]')

    base_dir = '/mnt/h/keti/topic/comparison_result/scATAC/E-MTAB-12919/fastq'
    download_tasks = []

    for line in lines[1:]:
        fields = line.strip().split('\t')
        if len(fields) <= max(ena_sample_idx, filename_idx, fastq_uri_idx):
            continue

        ena_sample = fields[ena_sample_idx]
        filename = fields[filename_idx]
        fastq_uri = fields[fastq_uri_idx]

        if not ena_sample or not filename or not fastq_uri:
            continue

        sample_dir = os.path.join(base_dir, ena_sample)
        os.makedirs(sample_dir, exist_ok=True)

        output_path = os.path.join(sample_dir, filename)
        download_tasks.append((fastq_uri, output_path))

    print(f'Total files to download: {len(download_tasks)}')

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(download_single_file, uri, path): (uri, path)
                   for uri, path in download_tasks}
        for future in as_completed(futures):
            uri, path = futures[future]
            try:
                future.result()
            except Exception as e:
                print(f'Error downloading {uri}: {str(e)}')


if __name__ == '__main__':
    sdrf_path = os.path.join(os.path.dirname(__file__), 'data', 'E-MTAB-12919.sdrf.txt')
    download_fastq_files(sdrf_path)
