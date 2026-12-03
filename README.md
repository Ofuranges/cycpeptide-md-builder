# CycAMP MD Builder

A workstation-hosted web interface for preparing paired linear and cyclic peptide
membrane systems for GROMACS. The browser previews individual PDBs with 3Dmol.js
and the prepared membrane systems with NGL. Downloads are real build outputs,
not coordinate data reconstructed from the previews.

**第一次使用：下载源码 → 配置本地 GROMACS 和膜模板（一次）→ 上传自己的 PDB → 生成并预览体系 → 下载 GROMACS ZIP。** 整个构建在用户自己的计算机上运行，不连接作者的工作站；无需把 PDB 提交到 GitHub。这个工具不是只下载源码就能运行模拟的独立安装包。

## 从 GitHub 到第一个本地体系

1. **下载项目。** 在 GitHub 页面选择 **Code → Download ZIP** 并解压，或执行以下命令。在包含 `server.py` 和 `deploy/` 的目录继续操作，不要双击 `index.html`。

   ```bash
   git clone https://github.com/Ofuranges/cycpeptide-md-builder.git
   cd cycpeptide-md-builder
   ```
2. **一次性准备运行环境。** 面向 Linux 工作站：需要 Bash、Python 3.10+ 和可执行的 [GROMACS](https://manual.gromacs.org/current/install-guide/index.html)。按下文“独立安装所需的外部文件”整理自己有权使用的两套膜模板、GROMACS 格式的 CHARMM36 July 2022 力场和 specbond.dat。`check` 是完整安装预检，会检查两套模板。已有两个输入 PDB 时无需 HighFold2；仅在需要生成环肽结构时配置它。只构建和下载不需要 Slurm。
3. **在本机启动网页。** 下面假设资源已放在 `$HOME/cycamp-resources`。如在别处，请修改该路径；先确认 `gmx --version` 或 `gmx_mpi --version` 能正常运行：

   ```bash
   PEPTIDE_MD_RESOURCES="$HOME/cycamp-resources" \
   PYTHON_BIN="$(command -v python3)" \
   GMX="$(command -v gmx || command -v gmx_mpi)" \
   bash deploy/workstation.sh configure
   bash deploy/workstation.sh check && bash deploy/workstation.sh serve
   ```

   此方式前台运行，不需要 sudo 或安装 systemd 服务。保持终端开启，在**同一台计算机**打开 http://127.0.0.1:18765 。默认个人模式用户名为 `lab`；在另一个终端执行 `cat ~/.config/peptide-md-builder/password` 查看本机生成的密码，不是作者的密码。路径需要更改时编辑 `~/.config/peptide-md-builder/site.env`，不要反复运行 configure。
4. **上传输入并构建。** 例如做首尾相连的环肽–DPPG 体系：上传自己的线性肽 PDB，选择“首尾相连”，再选“上传环肽 PDB”并上传同一条肽的环状结构。只有线性 PDB 时，可改选已配置的“HighFold2 生成”。选 DPPG、设置任务名，首次保留默认设置，不勾选“跳过 genion”或“体系搭建完成后直接运行 MD”，点击“生成文件”。**当前网页是成对构建：线性 PDB 必需，不支持只交一个环肽 PDB 或一条序列。**
5. **拿到并核对结果。** 在浏览器预览两套体系，点击“下载 GROMACS 文件 ZIP”。首尾环化案例的压缩包内应包含：

   ```text
   build_summary.json       # 本次任务的配置和输出清单
   linear/                  # 线性肽 + 膜，对照体系
   headtail/                # 首尾环肽 + 膜，目标体系
   ```

   各体系目录内核对 `system_ions.gro`（坐标）、`topol.top`（拓扑）、`index.ndx`（分组）、平衡/生产 MDP 和 `run_md_generated_*ns.sh`。不要只拷贝单个 GRO，拓扑还会引用其他文件。**下载到这里就已经得到了自己的体系。** 能量最小化、平衡和生产模拟是下一步；可将完整目录移到自己的计算节点，按该节点的 GROMACS 路径、GPU 与调度要求运行。网页预览不等于轨迹或模拟验证。

## 支持范围

| 膜模板 | 肽体系 | 输入 |
|---|---|---|
| 单组分 DPPG | 线性对照 + 首尾相连环肽 | 线性 PDB 必需；另上传环肽 PDB，或配置可选的 HighFold2 |
| POPE:POPG 3:1 | 线性对照 + 首尾相连或二硫键环肽 | 同上 |

这是体系准备工具，不计算 MIC。网页先在服务所在节点上执行构建；只有管理员启用且用户勾选提交时，生产模拟才通过 Slurm 申请 GPU。若实验室禁止在该节点执行构建，请先与管理员确定允许运行服务的节点。支持 ZIP 导出，不需要为下载文件而提交 GPU 作业。

## 工作站安装（不需要 sudo）

依赖：Linux、Bash、Python 3.10 或更新、站点安装的 GROMACS、相应本地资源。长期部署需要可用的 systemd 用户管理器。Slurm 和 HighFold2 分别为可选项。网页前后端本身不需要 pip/npm 安装，也不依赖在线 CDN。

已有旧版网站时，不覆盖它。将新版解压到单独目录，在新版目录下执行：

```bash
PEPTIDE_MD_RESOURCES="$HOME/Data/auto_md_web/bundled" \
PEPTIDE_MD_STATE="$HOME/Data/peptide-md-builder-state" \
PYTHON_BIN="$HOME/miniforge3/envs/md_data/bin/python3" \
GMX=/opt/gromacs20261/bin/gmx_mpi \
bash deploy/workstation.sh configure
bash deploy/workstation.sh check
bash deploy/workstation.sh install
```

首次 configure 生成私有配置 `~/.config/peptide-md-builder/site.env` 和随机密码文件 `~/.config/peptide-md-builder/password`。重复 configure 不覆盖旧设置。需要 HighFold2 时，在 site.env 中指定 `HIGHFOLD2_DIR` 和 `HIGHFOLD2_PYTHON` 的绝对路径。希望开放 Slurm 提交时，将 `PEPTIDE_MD_ALLOW_SLURM=0` 改为 `1`；先确认服务账号允许提交作业并设置站点配额。配置变更后执行 check 和 `systemctl --user restart peptide-md-builder-lab.service`。check 检查依赖，不代表真实构建已通过。

**为已部署的网站启用 HighFold2 CPU**：运行 `bash deploy/enable_highfold2_cpu.sh`。默认查找 `$HOME/Data/HighFold2/prediction.py` 和同目录下的 `conda/highfold2/bin/python3`；非默认安装可在命令前设置 `HIGHFOLD2_DIR` 和 `HIGHFOLD2_PYTHON`。脚本以网站预测子进程的环境验证 CLI 和 JAX CPU 设备，成功才更新 site.env；加 `--check-only` 不写配置。没有网页构建在运行时重启用户服务，再运行 `bash deploy/workstation.sh probe`。探针的 HighFold2 字段只表示正在运行的服务识别到了文件。实际预测还需要模型权重；请在网页选择“HighFold2 生成”，上传一份已知可用的线性 PDB，保持自动 MD 未勾选，以生成环肽 PDB 为验收。脚本不下载或分发预测器和模型权重。

### 让同事直接点链接（不用密码）

已有用户服务时，在**没有网页构建正在执行**时，用工作站终端运行：

```bash
bash deploy/workstation.sh link &&
systemctl --user restart peptide-md-builder-lab.service &&
bash deploy/workstation.sh probe
```

把 `Share URL (no password)` 后的地址发给同事，不是 127.0.0.1。默认从 SSH 连接或唯一私网 IPv4 推断；若多网卡或自动选择的地址不是同事能访问的网卡，用 `bash deploy/workstation.sh link 192.168.1.20` 显式指定（替换成工作站的真实内网 IP），再重启和 probe。地址只绑定一个私网接口。服务端 probe 不能证明另一台设备可达；请用同事的浏览器打开。打不开时由管理员检查网络路由、防火墙或 VPN，不要关闭防火墙。内网 HTTP 不加密，只能用于可信网络；未公开的结构建议走 HTTPS。

访客无需账号，网站首页自动设置会话 Cookie。预览和下载只在原浏览器会话内可用；Cookie 有效期 7 天，清除后旧链接不再可用（不表示文件自动删除）。访客输出单独在 `PEPTIDE_MD_STATE/link-visitors/` 下，不会公开旧网站的文件。匿名可搭建、下载及使用已配置的 HighFold2 CPU，但禁止用网站账号提交 Slurm。默认同时构建 1 个体系任务；全站最近 24 小时限 20 个访客任务，磁盘可用空间不足 5 GiB 时拒绝新任务。

若要让**校外任何人**也直接点开，请管理员提供专用 HTTPS 域名、证书和反向代理，经授权后执行 `bash deploy/workstation.sh link https://你的域名`（用真实 ASCII 域名替换），再重启及 probe。该模式后端只监听 127.0.0.1；代理须与服务同机，将网站根路径代理至本机服务端口，保留原始 Host 和 Origin，不缓存首页、API 或下载；上传上限匹配 16 MiB，读超时适配长时间同步构建。配置入站限流、服务 CPU/内存与磁盘配额、数据留存，以及确认 ZIP 内资源允许对外提供后，再开放域名。[Nginx 反向代理说明](https://nginx.org/en/docs/http/ngx_http_proxy_module.html#proxy_set_header)、[Nginx 限流说明](https://nginx.org/en/docs/http/ngx_http_limit_req_module.html)。脚本不会创建域名、证书或修改防火墙。

回退：执行 `bash deploy/workstation.sh private` 并重启同一服务，即恢复密码和本机监听。切换模式只更新独立的 link.env，不修改原 site.env、密码或 HighFold2 路径。

### 仅自己使用（密码模式）

默认监听工作站 `127.0.0.1:18765`，不使用旧版 8765。若端口被占用，修改 site.env 中的 `PEPTIDE_MD_PORT`，同步修改 SSH 隧道远端端口，不要终止其他人的服务。在自己的电脑运行（将 `USER@HOST` 替换为平时的 SSH 登录地址）：

```bash
ssh -o ExitOnForwardFailure=yes -N -L 127.0.0.1:18765:127.0.0.1:18765 USER@HOST
```

打开 http://127.0.0.1:18765 ，用网站账号 **lab** 登录。密码只在工作站的私有文件中查看；不是 SSH 或 GitHub 密码。此模式为单一信任组，不按人隔离或计费；不要把后台直接转发至公网。

| 操作 | 命令 |
|---|---|
| 带认证检查 HTTP 服务 | `bash deploy/workstation.sh probe` |
| 查看服务和日志 | `systemctl --user status peptide-md-builder-lab.service`；`journalctl --user -u peptide-md-builder-lab.service -n 50` |
| 检查退出登录后能否继续运行 | `loginctl show-user "$USER" -p Linger`；若为 no，请管理员确认站点政策 |
| 没有用户服务管理器，临时验证 | `bash deploy/workstation.sh serve`（前台；不要再启动第二个实例） |
| 停用新版 | `systemctl --user disable --now peptide-md-builder-lab.service`；不删除结果，也不取消已提交作业 |

## 独立安装所需的外部文件

仓库提供构建脚本，不随源码分发 CHARMM-GUI 输出、CHARMM36、specbond 数据、HighFold2 模型或 GROMACS。膜模板来源可参考 [CHARMM-GUI Membrane Builder](https://www.charmm-gui.org/?doc=input/membrane.bilayer)，力场来源请看 [MacKerell Lab 的 CHARMM36 Files for GROMACS](https://mackerell.umaryland.edu/charmm_ff.shtml)。使用与脚本、拓扑相匹配的 GROMACS 格式与版本，不要把其他版本仅重命名后使用。把 `PEPTIDE_MD_RESOURCES` 指向有下列结构的目录：

```text
templates/memb_gromacs/       # POPE:POPG 3:1 CHARMM-GUI GROMACS export
templates/memb_gromacs_dppg/  # DPPG CHARMM-GUI GROMACS export
forcefields/charmm36-jul2022.ff/
specbond/specbond.dat
```

保留模板原有的 step5_input.gro、topol.top、toppar/ 和 step6–7 的 MDP 文件。路径拼写须与上述布局一致。已有工作站可以直接引用旧版 bundled，无需复制旧项目的作业数据。

## 首次验收与数据管理

1. 运行 `python3 -m unittest discover -s tests` 检查网页访问和提交边界。此测试不执行 GROMACS。
2. 用已知可正常构建的一对 PDB 先选 DPPG，保持 Slurm 关闭；下载 ZIP，核查两个体系的 system_ions.gro、topol.top、build_summary.json，并确认两幅膜体系预览可打开。对混合膜模板重复一次。
3. 管理员允许后再启用 Slurm，用站点批准的短作业核对实际 job ID、队列与退出状态。网页提交的作业以服务账号计费。查看真实资源用量与日志，不要单凭界面判定运行成功。
4. 结果与预览位于 `PEPTIDE_MD_STATE/generated_systems` 与 `downloads`。两者均不属于源代码。建议使用有配额的数据盘，并在确认作业已结束、数据已备份后依站点政策清理。

## 发布与第三方声明

原创代码版权归 Ofuranges 所有，按 [MIT 许可证](LICENSE) 发布。两个随附查看器保留各自的许可说明：[3Dmol.js](vendor/3Dmol-min.js.LICENSE.txt)、[NGL](vendor/ngl.js.LICENSE.txt)。本项目的 MIT 许可证不替代这些声明，也不覆盖用户自行提供的膜模板、力场、模型权重或实验数据。
